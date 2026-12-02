"""Select a CD31 expansion from nested local-contrast rules on the original bookmarks."""

import csv

import cv2 as cv
import numpy as np
import tifffile as tf
from approved_pdpn import plane, read, write

# Decreasing requirements on donor-calibrated log intensity and local contrast.
RULES = [(0.72, 0.65, 2), (0.58, 0.45, 4), (0.44, 0.28, 6)]


def grow(raw, blood31, blood34, tissue, calibration, rule):
    """Extend at most the selected number of connected acquisition pixels."""
    from native_structure_objects import CROSS, smooth

    signal = smooth(cv.medianBlur(raw, 3), 0.65)
    stain = np.log1p(signal)
    bg, fg = calibration["background_log1p"], calibration["positive_log1p"]
    strength, contrast, steps = rule
    eligible = (
        (stain >= bg + strength * (fg - bg))
        & (stain - smooth(stain, 4) >= contrast)
        & tissue
    )
    # CD34 can anchor a lining only where CD31 itself passes both gates.
    result = blood31 | (eligible & blood34)
    for _ in range(steps):
        result |= eligible & (cv.dilate(result.astype("uint8"), CROSS) > 0)
    return result & ~blood31


def evaluate():
    import sys

    from prepare_review import BASE, DEST, read_rows, slide

    sys.path.insert(0, str(BASE / "review/method"))
    fields = read_rows("output/v29-candidate/faint/fields.csv")
    traces = read_rows("tmp/v29-source/scripts/uniform/faint_review_traces.csv")
    rows = []
    for entry in read(BASE / "project.qpproj")["images"]:
        tag = entry["imageName"]
        locs = [r for r in fields if r["image"] == tag and r["target"] == "Capillary"]
        cfg = read(BASE / "review" / (tag + ".json"))
        cache = DEST / "review/inputs" / tag
        base, cd34 = [
            tf.imread(cache / ("v32_" + k + ".tif")).astype(bool)
            for k in ("cd31", "cd34")
        ]
        tissue = cv.imread(str(BASE / "review/inputs" / tag / "tissue.png"), 0) > 0
        with tf.TiffFile(slide(entry)) as tif:
            raw = plane(tif, "CD31")
        for loc in locs:
            x, y, size = map(int, [loc["x_px"], loc["y_px"], loc["size_px"]])
            x0, y0 = max(0, x - 32), max(0, y - 32)
            region = np.s_[y0 : y + size + 32, x0 : x + size + 32]
            crop = np.s_[y - y0 : y - y0 + size, x - x0 : x - x0 + size]
            selected = [
                (r["reference"], r["xy"])
                for r in traces
                if (r["image"], r["target"], r["stratum"])
                == (tag, "Capillary", loc["stratum"])
            ]
            if loc["stratum"] == "background_control":
                selected.append(("background_field", None))
            for idx, rule in enumerate(RULES):
                addition = grow(
                    raw[region],
                    base[region],
                    cd34[region],
                    tissue[region],
                    cfg["calibration"]["CD31"],
                    rule,
                )[crop]
                for label, pts in selected:
                    line = np.ones((size, size), "uint8")
                    if pts:
                        line.fill(0)
                        points = np.array(
                            [list(map(int, v.split())) for v in pts.split("|")]
                        )
                        cv.polylines(line, [points], False, 1, 2)
                    rows.append(
                        {
                            "donor": tag,
                            "partition": loc["partition"],
                            "field": loc["stratum"],
                            "x": x,
                            "y": y,
                            "reference": label,
                            "rule": idx + 1,
                            "reference_pixels": int(line.sum()),
                            "v32_pixels": int((line & base[region][crop]).sum()),
                            "added_pixels": int((line & addition).sum()),
                        }
                    )
    review = DEST / "review"
    with (review / "cd31_sensitivity.csv").open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    results = []
    for idx, rule in enumerate(RULES, 1):
        selected = [r for r in rows if r["rule"] == idx]
        summary = {"rule": idx, "parameters": rule}
        for phase in ("calibration", "held_out"):
            phase_rows = [r for r in selected if r["partition"] == phase]
            summary[phase] = {
                key: sum(r["added_pixels"] for r in phase_rows if r["reference"] == key)
                for key in ("faint", "bright", "background", "background_field")
            }
        summary["eligible"] = all(
            summary[p]["faint"] > 0
            and summary[p]["background"] == 0
            and summary[p]["background_field"] == 0
            for p in ("calibration", "held_out")
        ) and all(
            r["added_pixels"] == 0
            for r in selected
            if r["reference"] == "background_field"
        )
        results.append(summary)
    chosen = next((r for r in results if r["eligible"]), None)
    write(review / "method/cd31_setting.json", {"selected": chosen, "results": results})
    print(results, flush=True)


if __name__ == "__main__":
    cv.setNumThreads(2)
    evaluate()
