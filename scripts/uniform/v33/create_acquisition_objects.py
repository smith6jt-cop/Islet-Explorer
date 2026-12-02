"""Create the five review masks. Both batch and QuPath reruns enter here."""

import argparse
import struct
import subprocess
import sys
from pathlib import Path

import cv2 as cv
import numpy as np
import tifffile as tf
from approved_pdpn import approved, classify, plane, read, write
from local_pdpn import classify_local
from pdpn_extension import grow_tracks, ridge_evidence
from sensitivity import grow
from structure_edges import bright_cd31_tips, bright_edges
from vessel_tracks import fit_pdpn_tracks, keep_supported_tracks

try:
    import native_structure_objects as native
except ModuleNotFoundError:
    sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
    import native_structure_objects as native


def old_shards(candidate, prior, pitch):
    def parts(mask):
        _, ids, stats, _ = cv.connectedComponentsWithStats(
            mask.astype("uint8"), connectivity=4
        )
        tiny = (stats[:, cv.CC_STAT_AREA] * pitch**2 < 1) & (
            stats[:, [cv.CC_STAT_WIDTH, cv.CC_STAT_HEIGHT]].max(axis=1) * pitch < 2
        )
        tiny[0] = False
        return ids, tiny

    ids, tiny = parts(prior)
    protected = tiny[ids] & candidate
    del ids
    ids, tiny = parts(candidate)
    tiny[np.unique(ids[protected])] = False
    return candidate & ~tiny[ids]


def fragments(mask, pdpn, pitch, level, gate):
    n, labels, stats, _ = cv.connectedComponentsWithStats(
        mask.astype("uint8"), connectivity=4
    )
    sizes = stats[:, cv.CC_STAT_AREA]
    sums = np.bincount(labels[mask], weights=pdpn[mask], minlength=n)
    means = sums / np.maximum(sizes, 1)
    ok = (means >= level) & (sizes * pitch**2 >= 4)
    ok[0] = False
    selected = ok if gate else np.arange(n) > 0
    if gate:
        mask = selected[labels]
    return mask, {
        "objects": int(selected.sum()),
        "pixels": int(sizes[selected].sum()),
        "area_um2": float(sizes[selected].sum() * pitch**2),
        "min_mean_pdpn": float(means[selected].min()) if selected.any() else None,
        "min_area_um2": float(sizes[selected].min() * pitch**2)
        if selected.any()
        else None,
        "below_gate_objects": int((selected & ~ok).sum()),
    }


def peak(mask, size=256):
    # Exhaustive sliding window including the last full field at each image edge.
    h, w = mask.shape
    sums = cv.boxFilter(
        mask.astype("uint8"),
        cv.CV_32S,
        (size, size),
        anchor=(0, 0),
        normalize=False,
        borderType=cv.BORDER_CONSTANT,
    )
    y, x = np.unravel_index(
        np.argmax(sums[: h - size + 1, : w - size + 1]), (h - size + 1, w - size + 1)
    )
    return [int(x), int(y), size, size]


def save_mask(path, mask):
    tf.imwrite(
        path,
        mask.astype("uint8"),
        metadata=None,
        compression="zlib",
        compressionargs={"level": 1},
    )


def create(slide, inputs, method, out):
    cv.setNumThreads(3)
    cfg = read(inputs / "approved.json")

    def prior(key):
        value = cv.imread(str(inputs / (key + ".png")), 0)
        if value is None:
            raise ValueError("Missing reviewed raster " + key)
        return value > 0

    def reference(key):
        ref = tf.imread(inputs / ("v32_" + key + ".tif")).astype(bool)
        if native.digest(ref) != cfg["v32_layers"][key]["sha256"]:
            raise ValueError("v32 reference differs from signed review " + key)
        return ref

    corrected, pdpn, stages = approved(inputs, out)
    pitch, py = cfg["pitch"]
    assert abs(pitch - py) < 1e-9
    level = cfg["level"]
    tissue = prior("tissue")
    corrected &= tissue
    v32_lymph = reference("pdpn")
    stages["v32_intersection_after_gate"] = int((corrected & v32_lymph).sum())
    stages["gated_native_pixels"] = int(corrected.sum())
    save_mask(out / "approved.tif", corrected)
    masks, scores = {}, {}
    edge_additions = {}
    calibration = dict(cfg["calibration"])
    selection = read(method / "cd31_setting.json")["selected"]
    with tf.TiffFile(slide) as tif:

        def channel(name):
            return plane(tif, name)

        masks["pdpn"] = corrected.copy()
        for key in ("nerve", "cd31", "cd34", "pdpn"):
            name = native.MARKERS[key]
            signal = native.smooth(
                pdpn if key == "pdpn" else cv.medianBlur(channel(name), 3), 0.65
            )
            if key == "pdpn" and cfg["corrected_pdpn_band"]:
                # The inherited PDPN anchors on these entries measured HLADR.
                # Repeat the v32 4-pixel sampling and log-median calibration
                # on the authenticated band and approved positive geometry.
                sampled = signal[::4, ::4]
                eligible = corrected[::4, ::4]
                other = np.zeros(eligible.shape, bool)
                for other_key in ("nerve", "cd31", "cd34"):
                    other |= prior(other_key)[::4, ::4]
                trusted = eligible & ~other
                foreground = sampled[trusted if trusted.any() else eligible]
                background = sampled[tissue[::4, ::4] & ~other & ~eligible]
                fg = np.log1p(np.median(foreground))
                bg = np.log1p(np.median(background))
                if not np.isfinite(fg) or not np.isfinite(bg) or fg <= bg:
                    raise ValueError("Insufficient authenticated PDPN contrast")
                calibration[name] = {
                    "positive_log1p": float(fg),
                    "background_log1p": float(bg),
                }
            params = calibration[name]
            bg, fg = (
                np.float32(params["background_log1p"]),
                np.float32(params["positive_log1p"]),
            )
            scores[key] = ((np.log1p(signal) - bg) / (fg - bg)).astype("float16")
            if key != "pdpn":
                original = native.fit_edges(prior(key), signal, tissue, pitch)
                # Segment tips can be dimmer than the median of the marker's
                # positive reference, particularly for B3TUBB. Require local
                # contrast as well as the donor-calibrated intensity floor.
                fraction = 0.50 if key == "nerve" else 0.72
                minimum = np.expm1(bg + fraction * (fg - bg))
                extra = bright_edges(original, signal, tissue, pitch, minimum)
                if key == "cd31":
                    extra = bright_cd31_tips(
                        extra, original, (np.log1p(signal) - bg) / (fg - bg), pitch
                    )
                masks[key] = original | extra
                edge_additions[key] = int((extra & ~original).sum())
            else:
                extra = bright_edges(masks[key], signal, tissue, pitch, level)
                edge_additions[key] = int((extra & ~masks[key]).sum())
                masks[key] |= extra
        collagen = reference("collagen")
        collagen_signal = native.smooth(cv.medianBlur(channel("ColIV"), 3), 0.65)
        positive = collagen_signal[::4, ::4][collagen[::4, ::4]]
        if len(positive):
            extra = bright_edges(
                collagen, collagen_signal, tissue, pitch, np.median(positive)
            )
            edge_additions["collagen"] = int((extra & ~collagen).sum())
            collagen |= extra
        del collagen_signal
        if selection:
            addition = grow(
                channel("CD31"),
                reference("cd31"),
                reference("cd34"),
                tissue,
                cfg["calibration"]["CD31"],
                selection["parameters"],
            )
            masks["cd31"] |= addition
    del signal
    both = masks["cd31"] & masks["cd34"]
    extension = read(method / "pdpn_extension.json").get(inputs.name)
    cd34_candidates = masks["cd34"].copy()
    # A supported CD34/PDPN overlap belongs to lymphatic endothelium. Nerve
    # competition and its tie margin still apply independently.
    nerve_veto = masks["nerve"] & (
        (scores["pdpn"] - scores["nerve"]) <= native.TIE_MARGIN
    )
    priority = masks["pdpn"] & cd34_candidates & ~nerve_veto
    competition = nerve_veto | (
        masks["cd31"] & ~cd34_candidates
        & ((scores["pdpn"] - scores["cd31"]) <= native.TIE_MARGIN)
    )
    # If a provisional lymphatic fragment later fails the raw object gate,
    # retain the winning alternative, including the normal nerve/blood tie.
    fallback_index = np.flatnonzero(masks["pdpn"] & (masks["cd31"] | cd34_candidates | masks["nerve"]))
    other = {k: masks[k].ravel()[fallback_index] for k in ("cd31", "cd34", "nerve")}
    nerve_score = scores["nerve"].ravel()[fallback_index]
    blood_score = np.maximum(*[
        np.where(other[k], scores[k].ravel()[fallback_index], -np.inf) for k in ("cd31", "cd34")
    ])
    has_blood = other["cd31"] | other["cd34"]
    nerve_wins = other["nerve"] & (~has_blood | (nerve_score - blood_score > native.TIE_MARGIN))
    blood_wins = has_blood & (~other["nerve"] | (blood_score - nerve_score > native.TIE_MARGIN))
    fallback = {"nerve": nerve_wins, "cd31": blood_wins & other["cd31"], "cd34": blood_wins & other["cd34"]}
    contested, ties = native.adjudicate(masks, scores)
    del scores
    masks["pdpn"] |= priority
    provisional = masks["pdpn"].ravel()[fallback_index]
    shared = both & masks["cd31"] & masks["cd34"]
    for key in ("nerve", "cd31", "cd34"):
        masks[key] = old_shards(masks[key], prior(key), pitch)
    # Both qualified markers are retained wherever the blood family won.
    masks["cd31"] |= shared
    masks["cd34"] |= shared
    assert np.array_equal(masks["cd31"] & masks["cd34"], shared)
    if inputs.name == "ND_6232":
        save_mask(out / "arbitration_stage.tif", masks["pdpn"])
    _, stages["arbitration"] = fragments(masks["pdpn"], pdpn, pitch, level, False)
    stages["v32_intersection_after_arbitration"] = int(
        (masks["pdpn"] & v32_lymph).sum()
    )
    masks["pdpn"], stages["final"] = fragments(masks["pdpn"], pdpn, pitch, level, True)
    if extension:
        stages["fragment_gate"] = stages["final"]
        base = masks["pdpn"]
        stages["v32_intersection_after_fragment_gate"] = int((base & v32_lymph).sum())
        competition |= (masks["nerve"] & ~priority) | (masks["cd31"] & ~cd34_candidates)
        allowed = tissue & ~competition
        extended = grow_tracks(
            pdpn, base, allowed, pitch, level, extension, ridge_evidence(pdpn, level)
        )
        masks["pdpn"], stages["final"] = fragments(extended, pdpn, pitch, level, True)
        assert not np.any(base & ~masks["pdpn"])
        assert not np.any((masks["pdpn"] & ~base) & ~allowed)
        if "local_normalization" in extension:
            prior_mask = masks["pdpn"]
            stages["ridge_extension"] = stages["final"]
            stages["v32_intersection_after_ridge_extension"] = int(
                (prior_mask & v32_lymph).sum()
            )
            local, normalized = classify_local(
                pdpn,
                prior_mask,
                tissue,
                allowed,
                pitch,
                level,
                extension["local_normalization"],
            )
            masks["pdpn"], stages["final"] = fragments(local, pdpn, pitch, level, True)
            assert not np.any((masks["pdpn"] & ~prior_mask) & ~allowed)
            save_mask(out / "before_normalization.tif", prior_mask)
            save_mask(out / "local_signal.tif", normalized)
            del normalized, local
        for name, layer in (
            ("before_extension", base),
            ("competition", competition),
        ):
            save_mask(out / (name + ".tif"), layer)
    baseline = masks["pdpn"]
    stages["before_outline_fit"] = stages["final"]
    stages["v32_intersection_before_outline_fit"] = int((baseline & v32_lymph).sum())
    if inputs.name == "ND_6232":
        save_mask(out / "before_outline_fit.tif", baseline)
    # ND_6232 has a dedicated local-background classifier for distinguishing
    # isolated speckles from vessels. Extend only its accepted structures.
    retained, proposed = fit_pdpn_tracks(pdpn, baseline, tissue & ~competition, pitch, level, allow_new=not extension)
    fitted = baseline.copy() if extension else fragments(retained, pdpn, pitch, level, True)[0]
    for fraction in (1.0, 0.65, 0.4, 0.0):
        accepted, _ = fragments(fitted | (proposed & (pdpn >= level * fraction)), pdpn, pitch, level, True)
        fitted |= accepted
    fitted = keep_supported_tracks(fitted, baseline, pitch)
    masks["pdpn"], stages["final"] = fragments(fitted, pdpn, pitch, level, True)
    if not np.array_equal(fitted, masks["pdpn"]):
        raise AssertionError("Incremental PDPN fitting lost a qualified fragment")
    assert not np.any((fitted & ~baseline) & (competition | ~tissue))
    restore = provisional & ~fitted.ravel()[fallback_index]
    for k in ("nerve", "cd31", "cd34"):
        recovered = fallback_index[restore & fallback[k]]
        masks[k].ravel()[recovered] = True
        if len(recovered):
            masks[k] = old_shards(masks[k], prior(k), pitch)
    shared.ravel()[fallback_index[restore & fallback["cd31"] & fallback["cd34"]]] = True
    masks["cd31"] |= shared
    masks["cd34"] |= shared
    priority_wins = masks["pdpn"] & cd34_candidates
    priority_stats = {
        "CD31_tip_core_score": 1.05,
        "PDPN_outline_gained": int((fitted & ~baseline).sum()),
        "PDPN_outline_removed": int((baseline & ~fitted).sum()),
        "alternative_pixels_restored": {k: int(masks[k].ravel()[fallback_index[restore & fallback[k]]].sum()) for k in fallback},
        "pre_gate_overlap": int(priority.sum()),
        "final_lymphatic_on_CD34_candidate": int(priority_wins.sum()),
        "from_provisional_CD34": int((priority_wins & masks["cd34"]).sum()),
        "from_provisional_CD31": int((priority_wins & masks["cd31"]).sum()),
        "bright_edge_candidates": edge_additions,
    }
    for key in ("cd31", "cd34", "nerve"):
        masks[key] &= ~fitted
    shared &= ~fitted
    assert np.array_equal(shared, masks["cd31"] & masks["cd34"])
    masks["collagen"] = collagen
    save_mask(out / "priority_pdpn.tif", priority_wins)
    overlap = native.pairs(masks)
    assert all(overlap[k] == 0 for k in ("nerve_blood", "nerve_lymph", "blood_lymph"))
    records, fields = {}, {}
    for key, mask in masks.items():
        assert not np.any(mask & ~tissue)
        ref = reference(key)
        added, removed = mask & ~ref, ref & ~mask
        save_mask(out / (key + ".tif"), mask)
        wkb = out / (key + ".wkb")
        subprocess.run(
            [method / "polygonize", out / (key + ".tif"), wkb],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        with wkb.open("rb") as stream:
            (count,) = struct.unpack(">I", stream.read(4))
        records[key] = {
            "objects": count,
            "pixels": int(mask.sum()),
            "sha256": native.digest(mask),
            "prior_sha256": native.digest(ref),
            "v32_pixels": int(ref.sum()),
            "added": int(added.sum()),
            "removed": int(removed.sum()),
        }
        if key == "pdpn":
            fields["Largest removed PDPN area"] = peak(removed)
            fields["Retained lymphatic signal"] = peak(mask & ref)
        if key in ("cd31", "cd34"):
            fields[key.upper() + " changes"] = peak(added if added.any() else removed)
            save_mask(out / (key + "_added.tif"), added)
        if key == "cd31" and selection:
            save_mask(out / "cd31_expansion.tif", mask & addition & ~ref)
    assert records["pdpn"]["objects"] == stages["final"]["objects"]
    write(
        out / "metrics.json",
        {
            "structure_priority": priority_stats,
            "native_shape": list(tissue.shape),
            "native_pitch_um": [pitch, py],
            "layers": records,
            "pdpn_stages": stages,
            "competition_calibration": calibration,
            "overlap": overlap,
            "both_qualified_blood_wins": int(shared.sum()),
            "contested": int(contested.sum()),
            "ambiguous": ties,
            "fields": fields,
            "cd31_setting": selection,
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("slide", "inputs", "output"):
        parser.add_argument(key, type=Path)
    a = parser.parse_args()
    method = Path(__file__).resolve().parent
    a.output.mkdir(parents=True, exist_ok=True)
    classify(a.slide, a.inputs, method, a.output)
    create(a.slide, a.inputs, method, a.output)
