"""Compare the previous saved v33 rasters with the current acquisition-pixel masks."""

import argparse
import hashlib
from pathlib import Path

import cv2 as cv
import numpy as np
import tifffile as tf
from approved_pdpn import read
from prepare_review import DEST, WORK, read_rows
from review_fields import table


def audit(previous, exported):
    changes, controls = [], []
    saved = DEST / "review"
    sentinel = read_rows(saved / "cd31_sensitivity.csv")
    traces = read_rows("tmp/v29-source/scripts/uniform/faint_review_traces.csv")
    for entry in read(DEST / "project.qpproj")["images"]:
        tag = entry["imageName"]
        meta = read(WORK / tag / "metrics.json")
        assert meta["structure_priority"]["CD31_tip_core_score"] == 1.05
        previous_summary = read(previous / "review" / (tag + ".json"))
        lymph = tf.imread(WORK / tag / "pdpn.tif").astype(bool)
        priority = tf.imread(WORK / tag / "priority_pdpn.tif").astype(bool)
        assert not (priority & ~lymph).any()
        for key, layer in meta["layers"].items():
            old = cv.imread(str(exported / tag / (key + ".png")), cv.IMREAD_GRAYSCALE)
            assert (
                hashlib.sha256(old).hexdigest()
                == previous_summary["layers"][key]["sha256"]
            )
            old = old > 0
            new = lymph if key == "pdpn" else tf.imread(WORK / tag / (key + ".tif")) > 0
            gained, lost = new & ~old, old & ~new
            changes.append(
                {
                    "donor": tag,
                    "marker": key,
                    "previous_objects": int(previous_summary["layers"][key]["objects"]),
                    "current_objects": layer["objects"],
                    "previous_pixels": int(old.sum()),
                    "current_pixels": layer["pixels"],
                    "added": int(gained.sum()),
                    "removed": int(lost.sum()),
                    "previous_marker_pixels_now_priority_lymphatic": int(
                        (old & priority).sum()
                    ),
                    "previous_sha256": previous_summary["layers"][key]["sha256"],
                    "current_sha256": layer["sha256"],
                }
            )
            if key != "cd31":
                continue
            for r in sentinel:
                if (
                    r["donor"] != tag
                    or int(r["rule"]) != 1
                    or r["reference"] not in ("background", "background_field")
                ):
                    continue
                x, y = int(r["x"]), int(r["y"])
                mask = np.ones((256, 256), "uint8")
                if r["reference"] == "background":
                    pts = next(
                        row["xy"]
                        for row in traces
                        if (
                            row["image"],
                            row["target"],
                            row["stratum"],
                            row["reference"],
                        )
                        == (tag, "Capillary", r["field"], "background")
                    )
                    mask.fill(0)
                    cv.polylines(
                        mask,
                        [np.int32([list(map(int, v.split())) for v in pts.split("|")])],
                        False,
                        1,
                        2,
                    )
                region = np.s_[y : y + 256, x : x + 256]
                controls.append(
                    {
                        "donor": tag,
                        "field": r["field"],
                        "reference": r["reference"],
                        "partition": r["partition"],
                        "before": int((old[region] & mask).sum()),
                        "after": int((new[region] & mask).sum()),
                        "gained": int((gained[region] & mask).sum()),
                        "lost": int((lost[region] & mask).sum()),
                    }
                )
    table(saved / "boundary_change_counts.csv", changes)
    table(saved / "cd31_boundary_controls.csv", controls)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("previous", type=Path)
    parser.add_argument("exported", type=Path)
    args = parser.parse_args()
    audit(args.previous, args.exported)
