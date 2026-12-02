"""Create native-resolution structure masks from a multiplex OME slide and reviewed QuPath masks.

The input directory contains native PNG rasters named nerve, cd31, cd34, pdpn,
v30 (the pre-vessel-exclusion lymphatic mask), collagen and tissue. The output
directory receives one TIFF per structure and a donor calibration/audit record.
"""

import argparse
import hashlib
import json
import math
from pathlib import Path
from xml.etree import ElementTree

import cv2 as cv
import numpy as np
import tifffile

MARKERS = {
    "nerve": "B3TUBB",
    "cd31": "CD31",
    "cd34": "CD34",
    "pdpn": "PDPN",
    "collagen": "ColIV",
}
BORDER = cv.getStructuringElement(cv.MORPH_ELLIPSE, (5, 5))
CROSS = cv.getStructuringElement(cv.MORPH_CROSS, (3, 3))
TIE_MARGIN = 0.12


def smooth(image, sigma):
    # Match QuPath 0.7 ImageOps.Filters.gaussian kernel and border extension.
    radius = math.ceil(3 * sigma) + 1
    size = 2 * radius + 1
    return cv.GaussianBlur(
        image.astype(np.float32, copy=False),
        (size, size),
        sigma,
        borderType=cv.BORDER_REPLICATE,
    )


def digest(mask):
    return hashlib.sha256(np.ascontiguousarray(mask, dtype=np.uint8) * 255).hexdigest()


def pairs(masks):
    nerve, blood, lymph = masks["nerve"], masks["cd31"] | masks["cd34"], masks["pdpn"]
    return {
        "nerve_blood": int((nerve & blood).sum()),
        "nerve_lymph": int((nerve & lymph).sum()),
        "blood_lymph": int((blood & lymph).sum()),
        "shared_cd31_cd34": int((masks["cd31"] & masks["cd34"]).sum()),
        **{
            "collagen_" + k: int((masks["collagen"] & masks[k]).sum())
            for k in ("nerve", "cd31", "cd34", "pdpn")
        },
    }


def wall_context(channel, tissue, pitch):
    levels = {}

    def positive(name):
        signal = smooth(channel(name), 1.1)
        level = float(np.percentile(signal[::4, ::4][tissue[::4, ::4]], 96))
        levels[name] = level
        return (signal > level).astype(np.uint8)

    muscle = positive("SMA")
    lining = positive("CD31") | positive("CD34")
    seed = (smooth(muscle, 8 / pitch) > 0.115) & (smooth(lining, 10 / pitch) > 0.075)
    wall = (smooth(seed, 4 / pitch) > 0.12).astype(np.uint8)
    # Follow the full muscular wall, including its outer edge, as in v31.
    broad = (smooth(muscle, 4 / pitch) > 0.22) & (
        cv.distanceTransform(1 - wall, cv.DIST_L2, 5) < 60 / pitch
    )
    n, ids = cv.connectedComponents(wall | broad.astype(np.uint8), connectivity=8)
    linked = np.zeros(n, bool)
    linked[np.unique(ids[wall > 0])] = True
    linked[0] = False

    def disk(um):
        r = max(1, round(um / pitch))
        return cv.getStructuringElement(cv.MORPH_ELLIPSE, (2 * r + 1, 2 * r + 1))

    cuff = cv.dilate((linked[ids] & broad).astype(np.uint8), disk(6))
    del ids, broad
    guarded = wall | cuff
    closed = cv.morphologyEx(guarded, cv.MORPH_CLOSE, disk(2.5))
    n, pockets, stats, _ = cv.connectedComponentsWithStats(1 - closed, connectivity=4)
    sizes = np.maximum(stats[:, cv.CC_STAT_AREA], 1)
    fill = (sizes * pitch**2 >= 40) & (sizes * pitch**2 <= 450000)
    for name, quantile, tolerance in [("DAPI", 75, 0.09), ("panCK", 65, 0.12)]:
        plane = channel(name)
        level = np.percentile(plane[::4, ::4][tissue[::4, ::4]], quantile)
        fill &= np.bincount(pockets[plane > level], minlength=n) < tolerance * sizes
    for edge in (pockets[0], pockets[-1], pockets[:, 0], pockets[:, -1]):
        fill[edge] = False
    fill[0] = False
    return wall, (guarded.astype(bool) | fill[pockets]), levels


def fit_edges(source, signal, tissue, pitch):
    """Use local foreground/background contrast only within two acquisition pixels of the outline."""
    old = source.astype(np.uint8)
    out = np.empty_like(source)
    stride, halo = 768, 26
    for y in range(0, old.shape[0], stride):
        for x in range(0, old.shape[1], stride):
            top, left = max(0, y - halo), max(0, x - halo)
            region = np.s_[top : y + stride + halo, left : x + stride + halo]
            prior, stain = old[region], np.log1p(signal[region])
            inner = cv.erode(prior, CROSS)
            dilated = cv.dilate(prior, BORDER)
            # Inner and outer sample bands provide paired local references on both
            # sides of each edge. Keep the prior on edges with reversed contrast.
            fg = cv.erode(prior, CROSS).astype(np.float32)
            bg = (1 - cv.dilate(prior, CROSS)).astype(np.float32)
            bg *= tissue[region]
            sigma = 1.5 / pitch
            wf, wb = smooth(fg, sigma), smooth(bg, sigma)
            hi = smooth(stain * fg, sigma) / np.maximum(wf, 1e-6)
            lo = smooth(stain * bg, sigma) / np.maximum(wb, 1e-6)
            supported = (wf > 0.025) & (wb > 0.025) & (hi > lo + 0.2)
            fraction = np.where(prior > 0, 0.4, 0.6).astype(np.float32)
            edge = np.where(supported, stain > lo + fraction * (hi - lo), prior)
            candidate = (inner > 0) | ((dilated > 0) & edge)
            h, w = out[y : y + stride, x : x + stride].shape
            out[y : y + h, x : x + w] = candidate[
                y - top : y - top + h, x - left : x - left + w
            ]
    return out & tissue


def adjudicate(masks, scores):
    """Blood wins or loses as one family; preserve both blood markers wherever both qualify."""
    blood = masks["cd31"] | masks["cd34"]
    count = masks["nerve"].astype(np.uint8) + blood + masks["pdpn"]
    contested = count > 1

    def evidence(k):
        return np.where(masks[k][contested], scores[k][contested], -np.inf)

    support = np.stack(
        [
            evidence("nerve"),
            np.maximum(evidence("cd31"), evidence("cd34")),
            evidence("pdpn"),
        ]
    )
    ranking = np.sort(support, axis=0)
    tie = ranking[-1] - ranking[-2] <= TIE_MARGIN
    winner = np.argmax(support, axis=0)
    for key, group in [("nerve", 0), ("cd31", 1), ("cd34", 1), ("pdpn", 2)]:
        masks[key][contested] &= (winner == group) & ~tie
    return contested, int(tie.sum())


def run(slide, priors, output):
    output.mkdir(parents=True, exist_ok=True)
    with tifffile.TiffFile(slide) as data:
        pixels = ElementTree.fromstring(data.ome_metadata).find(".//{*}Pixels")
        names = [ch.get("Name") for ch in pixels.findall("{*}Channel")]
        units = {"mm": 1000, "µm": 1, "μm": 1, "um": 1, "nm": 0.001}
        px, py = [
            float(pixels.get("PhysicalSize" + axis))
            * units[pixels.get("PhysicalSize" + axis + "Unit", "µm")]
            for axis in "XY"
        ]
        if abs(px - py) > 0.001 * px:
            raise ValueError("This cohort rule requires square native pixels")

        def channel(name):
            return data.series[0].pages[names.index(name)].asarray(maxworkers=2)

        def mask(name):
            image = cv.imread(str(priors / (name + ".png")), cv.IMREAD_GRAYSCALE)
            if image is None or image.shape != data.series[0].shape[-2:]:
                raise ValueError("Missing or unregistered native raster: " + name)
            return image > 0

        source = {k: mask(k) for k in MARKERS}
        tissue = mask("tissue")
        wall, guard, levels = wall_context(channel, tissue, px)
        cv.imwrite(str(output / "wall-seed.png"), wall)
        masks, scores, calibration, edge_stats = {}, {}, {}, {}
        families = (
            source["nerve"].astype(np.uint8)
            + (source["cd31"] | source["cd34"])
            + source["pdpn"]
        )
        for key, marker in MARKERS.items():
            prior = source[key]
            signal = smooth(cv.medianBlur(channel(marker), 3), 0.65)
            footprint = fit_edges(prior, signal, tissue, px)
            if key == "pdpn":
                # Preserve the reviewed outer extent of v31 and its prior field of support.
                footprint &= ~guard & (mask("v30") | prior)
            if key != "collagen":
                sampled = signal[::4, ::4]
                prior_sample = prior[::4, ::4]
                trusted = prior_sample & (families[::4, ::4] == 1)
                foreground = sampled[trusted if trusted.any() else prior_sample]
                bg = np.log1p(
                    np.median(sampled[tissue[::4, ::4] & (families[::4, ::4] == 0)])
                )
                fg = np.log1p(np.median(foreground))
                if fg <= bg:
                    raise ValueError("Insufficient independent contrast for " + marker)
                calibration[marker] = {
                    "background_log1p": float(bg),
                    "positive_log1p": float(fg),
                }
                # Float16 is sufficient for the 0.12 decision margin.
                scores[key] = ((np.log1p(signal) - bg) / (fg - bg)).astype(np.float16)
            add, drop = signal[footprint & ~prior], signal[prior & ~footprint]
            edge_stats[key] = {
                "added": len(add),
                "removed": len(drop),
                "median_added": float(np.median(add)) if add.size else None,
                "median_removed": float(np.median(drop)) if drop.size else None,
            }
            masks[key] = footprint
    before = pairs(source)
    pre = pairs(masks)
    contested, ties = adjudicate(masks, scores)
    del scores
    for key, candidate in masks.items():
        # Prevent isolated shards introduced by refitting or splitting from
        # becoming new objects. Preserve tiny objects already present in review.
        def small_parts(binary):
            _, ids, stats, _ = cv.connectedComponentsWithStats(
                binary.astype(np.uint8), connectivity=4
            )
            small = (stats[:, cv.CC_STAT_AREA] * px * py < 1) & (
                np.maximum(stats[:, cv.CC_STAT_WIDTH], stats[:, cv.CC_STAT_HEIGHT]) * px
                < 2
            )
            small[0] = False
            return ids, small

        ids, small = small_parts(source[key])
        tiny_prior = small[ids]
        del ids
        ids, small = small_parts(candidate)
        small[np.unique(ids[tiny_prior & candidate])] = False
        masks[key] = candidate & ~small[ids]
        edge_stats[key]["new_shard_pixels_removed"] = int(
            candidate.sum() - masks[key].sum()
        )
    after = pairs(masks)
    assert not any(after[k] for k in ("nerve_blood", "nerve_lymph", "blood_lymph"))
    # All polygon edges follow the four-connected native raster exactly.
    records = {}
    for k, m in masks.items():
        assert not np.any(m & ~tissue)
        tf = output / (k + ".tif")
        tifffile.imwrite(
            tf,
            m.astype(np.uint8),
            metadata=None,
            compression="zlib",
            compressionargs={"level": 1},
        )
        records[k] = {
            "pixels": int(m.sum()),
            "source_pixels": int(source[k].sum()),
            "sha256": digest(m),
            "prior_sha256": digest(source[k]),
        }
    assert not np.any(guard & masks["pdpn"])
    shared_before = source["cd31"] & source["cd34"]
    # Select a repeatable review field containing conflicting prior structures.
    step = 256
    density = cv.resize(
        contested.astype(np.float32),
        (max(1, contested.shape[1] // step), max(1, contested.shape[0] // step)),
        interpolation=cv.INTER_AREA,
    )
    iy, ix = np.unravel_index(np.argmax(density), density.shape)
    x, y = [
        round(p * n / d)
        for p, n, d in [
            (ix, contested.shape[1], density.shape[1]),
            (iy, contested.shape[0], density.shape[0]),
        ]
    ]
    record = {
        "native_pitch_um": [px, py],
        "native_shape": list(tissue.shape),
        "wall_thresholds": levels,
        "calibration": calibration,
        "source_overlap": before,
        "edge_fit_overlap": pre,
        "final_overlap": after,
        "edge_fit": edge_stats,
        "layers": records,
        "contested": int(contested.sum()),
        "ambiguous": ties,
        "retained_prior_shared": int(
            (shared_before & masks["cd31"] & masks["cd34"]).sum()
        ),
        "bookmark": [
            x,
            y,
            min(step, tissue.shape[1] - x),
            min(step, tissue.shape[0] - y),
        ],
    }
    (output / "metrics.json").write_text(json.dumps(record, indent=2) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("slide", "priors", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    cv.setNumThreads(3)
    run(args.slide, args.priors, args.output)
