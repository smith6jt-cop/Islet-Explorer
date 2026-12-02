"""Reconcile the verified QuPath entries, audit tables and review guide."""

import math
import shutil

import cv2 as cv
import tifffile as tf
from approved_pdpn import read, write
from create_v33 import old_shards
from prepare_review import BASE, DEST, SOURCE, WORK
from review_fields import landmarks, table

REVIEW = DEST / "review"
NAMES = {
    "pdpn": "Lymphatic",
    "cd31": "Capillary",
    "cd34": "CD34 sensitive",
    "nerve": "Nerve",
    "collagen": "Collagen IV",
}


def change_row(tag, data, inputs):
    cfg = read(inputs / "approved.json")
    row = {
        "donor": tag,
        "unchanged_detections": data["detections"],
        "preserved_objects": data["preserved_objects"],
        "PDPN_band_one_based": data["pdpn_band_one_based"],
        "PDPN_level_raw": data["pdpn_stages"]["level"],
    }
    for key, name in NAMES.items():
        m = data["layers"][key]
        row.update(
            {
                key + "_v32_objects": int(cfg["v32_objects"][name]),
                key + "_v33_objects": int(m["objects"]),
                key + "_v32_pixels": int(m["v32_pixels"]),
                key + "_v33_pixels": int(m["pixels"]),
                key + "_gained_pixels": int(m["added"]),
                key + "_lost_pixels": int(m["removed"]),
            }
        )
        assert int(m["v32_pixels"]) + int(m["added"]) - int(m["removed"]) == int(
            m["pixels"]
        )
        if key in ("cd31", "cd34"):
            final = tf.imread(WORK / tag / (key + ".tif")).astype(bool)
            old = tf.imread(inputs / ("v32_" + key + ".tif")).astype(bool)
            prior = cv.imread(str(inputs / (key + ".png")), 0) > 0
            standard = old_shards(final, prior, data["native_pitch_um"][0])
            row[key + "_gained_with_standard_fragment_rule"] = int(
                (standard & ~old).sum()
            )
            row[key + "_gained_by_retaining_both_markers"] = int(
                (final & ~standard & ~old).sum()
            )
            assert row[key + "_gained_with_standard_fragment_rule"] + row[
                key + "_gained_by_retaining_both_markers"
            ] == int(m["added"])
    for key, value in data["overlap"].items():
        row[key + "_pixels"] = int(value)
    row["CD31_sensitivity_expansion_pixels"] = (
        0
        if data.get("cd31_setting") is None
        else int(tf.imread(WORK / tag / "cd31_expansion.tif").sum())
    )
    return row


def stage_rows(tag, data, row):
    p = data["pdpn_stages"]
    rows = []
    area = read(REVIEW / "comparisons" / tag / "classification_areas.json")
    for name in (
        "v32",
        "classified",
        "gated",
        "arbitration",
        *(["fragment_gate"] if "fragment_gate" in p else []),
        *(["ridge_extension"] if "ridge_extension" in p else []),
        *(["before_outline_fit"] if "before_outline_fit" in p else []),
        "final",
    ):
        if name == "v32":
            n, px = row["pdpn_v32_objects"], row["pdpn_v32_pixels"]
        else:
            n = int(p[name]["objects"])
            px = int(
                area["classified_native_pixels"]
                if name == "classified"
                else p["gated_native_pixels"]
                if name == "gated"
                else p[name]["pixels"]
            )
        rows.append(
            {
                "donor": tag,
                "stage": name,
                "objects": n,
                "native_pixels": px,
                "native_area_um2": px * math.prod(data["native_pitch_um"]),
                "historical_gate_area_um2": p[name]["area_um2"]
                if name in ("classified", "gated")
                else "",
            }
        )
    return rows


def nd6232_removals(stages, change, replay):
    rows = [r for r in stages if r["donor"] == "ND_6232"]
    src = change["pdpn_v32_pixels"]
    key = "ND_6232"
    s = replay["pdpn_stages"]
    d = read(REVIEW / "comparisons" / key / "classification_areas.json")
    intersection = [
        src,
        src - d["v32_pixels_outside_rebuilt_classifier"],
        int(s["v32_intersection_after_gate"]),
        int(s["v32_intersection_after_arbitration"]),
        *(
            [int(s["v32_intersection_after_fragment_gate"])]
            if "fragment_gate" in s
            else []
        ),
        *(
            [int(s["v32_intersection_after_ridge_extension"])]
            if "ridge_extension" in s
            else []
        ),
        *([int(s["v32_intersection_before_outline_fit"])] if "before_outline_fit" in s else []),
        src - change["pdpn_lost_pixels"],
    ]
    old = tf.imread(REVIEW / "inputs" / key / "v32_pdpn.tif") > 0
    final = tf.imread(WORK / key / "pdpn.tif") > 0
    # Earlier mask history for the same pixels that disappeared in v33.
    removed = old & ~final
    prior_dir = BASE / "review/inputs" / key
    inherited = {
        name: int((removed & (cv.imread(str(prior_dir / file), 0) > 0)).sum())
        for name, file in (
            ("present_in_v30", "v30.png"),
            ("present_in_v31", "pdpn.png"),
        )
    }
    breakdown = []
    for i, r in enumerate(rows):
        breakdown.append(
            {
                **r,
                "v32_pixels_remaining": intersection[i],
                "v32_pixels_removed_at_step": 0
                if i == 0
                else max(0, intersection[i - 1] - intersection[i]),
                "v32_pixels_recovered_at_step": 0
                if i == 0
                else max(0, intersection[i] - intersection[i - 1]),
            }
        )
    # Extending a branch or winning a CD34 overlap can
    # recover pixels during the same step that rejects other v32 pixels.
    files = {
        "gated": "approved",
        "arbitration": "arbitration_stage",
        "fragment_gate": "before_extension",
        "ridge_extension": "before_normalization",
        "before_outline_fit": "before_outline_fit",
        "final": "pdpn",
    }
    before = None
    for row in breakdown:
        filename = files.get(row["stage"])
        if not filename:
            continue
        current = tf.imread(WORK / key / (filename + ".tif")) > 0
        if before is not None:
            row["v32_pixels_removed_at_step"] = int((old & before & ~current).sum())
            row["v32_pixels_recovered_at_step"] = int((old & current & ~before).sum())
        before = current
    table(REVIEW / "ND_6232_removals.csv", breakdown)
    assert (
        sum(
            r["v32_pixels_removed_at_step"] - r["v32_pixels_recovered_at_step"]
            for r in breakdown
        )
        == change["pdpn_lost_pixels"]
    )
    return inherited


def main():
    cv.setNumThreads(2)
    entries = read(DEST / "project.qpproj")["images"]
    assert (
        len(entries) == len({e["imageName"] for e in entries}) == 20
        and entries[0]["imageName"] == "ND_6232"
    )
    overlays = read(REVIEW / "overlay_checks.json")
    replay = read(REVIEW / "rerun_ND_6232.json")
    assert replay["archive_geometry_equal"] and set(overlays) == {
        e["imageName"] for e in entries
    }
    aab_replay = read(REVIEW / "rerun_Aab_6450.json")
    assert aab_replay["pdpn_stages"]["reference_geometry_equal"]
    changes, stages, physical = [], [], []
    corrected_cells = 0
    for entry in entries:
        tag = entry["imageName"]
        data = read(REVIEW / (tag + ".json"))
        generated = read(WORK / tag / "metrics.json")
        assert all(
            data["layers"][k]["sha256"] == v["sha256"]
            for k, v in generated["layers"].items()
        )
        if "all-donor-20260921-restored" in entry["serverBuilder"]["uri"]:
            assert "competition_calibration" in data
            assert (
                data["competition_calibration"] == generated["competition_calibration"]
            )
        assert data["saved_masks_equal"] and data["preserved_inventory_equal"]
        assert all(
            data["overlap"][key] == 0
            for key in ("nerve_blood", "nerve_lymph", "blood_lymph")
        )
        assert data["both_qualified_blood_wins"] == data["overlap"]["shared_cd31_cd34"]
        p = data["pdpn_stages"]
        final = p["final"]
        if p.get("baseline_kind") == "physical_acquisition":
            assert p["reference_geometry_equal"] and not p["archive_geometry_equal"]
            assert data["pdpn_band_one_based"] == 9
            physical.append(tag)
            corrected_cells += int(data["cell_marker_entries_corrected"])
        else:
            assert p["archive_geometry_equal"]
        assert final["below_gate_objects"] == 0
        if final["objects"]:
            assert final["min_mean_pdpn"] >= p["level"] and final["min_area_um2"] >= 4
        if tag in ("ND_6232", "Aab_6450"):
            reproduced = replay if tag == "ND_6232" else aab_replay
            assert reproduced["mask_sha256"] == {
                k: v["sha256"] for k, v in data["layers"].items()
            }
        inputs = REVIEW / "inputs" / tag
        row = change_row(tag, data, inputs)
        changes.append(row)
        stages.extend(stage_rows(tag, data, row))
        actual = landmarks(tag, data)
        data["review_fields"] = actual
        write(REVIEW / (tag + ".json"), data)
    table(REVIEW / "donor_changes.csv", changes)
    table(REVIEW / "pdpn_stages.csv", stages)
    inherited = nd6232_removals(stages, changes[0], replay)
    summary = {
        "verified_entries": len(changes),
        "native_masks_verified": len(changes) * len(NAMES),
        "detections_preserved": sum(r["unchanged_detections"] for r in changes),
        "unrelated_objects_preserved": sum(r["preserved_objects"] for r in changes),
        "approved_archives_matched": sum(read(REVIEW / (row["donor"] + ".json"))["pdpn_stages"]["archive_geometry_equal"] for row in changes),
        "physical_acquisition_baselines_matched": len(physical),
        "acquisition_rebuilt_entries": sorted(physical),
        "corrected_cell_measurements": corrected_cells,
        "invalid_final_PDPN_objects": 0,
        "exclusive_shared_pixels": 0,
        "CD31_CD34_shared_pixels": sum(r["shared_cd31_cd34_pixels"] for r in changes),
        "v32_lymphatic_objects": sum(r["pdpn_v32_objects"] for r in changes),
        "v33_lymphatic_objects": sum(r["pdpn_v33_objects"] for r in changes),
        "ND_6232_rerun_native_masks_matched": len(replay["mask_sha256"]),
        "Aab_6450_rerun_native_masks_matched": len(aab_replay["mask_sha256"]),
        "ND_6232_removed_pixel_history": inherited,
        "corrected_OME_entries": [
            e["imageName"]
            for e in entries
            if e["imageName"] in physical or "all-donor-20260921-restored" in e["serverBuilder"]["uri"]
        ],
        "CD31_expansion_selected": read(REVIEW / "method/cd31_setting.json")[
            "selected"
        ],
        "lymphatic_on_qualified_CD34_pixels": sum(
            read(REVIEW / (e["imageName"] + ".json"))["structure_priority"][
                "final_lymphatic_on_CD34_candidate"
            ]
            for e in entries
        ),
        "review_status": "candidate",
    }
    write(REVIEW / "verification.json", summary)
    shutil.copy2(SOURCE / "README.txt", DEST / "README.txt")
    print(summary, flush=True)


if __name__ == "__main__":
    main()
