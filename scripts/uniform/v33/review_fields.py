"""Package native-pixel field overlays and quantitative controls for the review."""

import csv
import shutil
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import cv2 as cv
import numpy as np
import tifffile as tf
from approved_pdpn import paint_native, plane, read, write
from PIL import Image, ImageDraw
from prepare_review import BASE, DEST, REVIEW_FIELDS, SOURCE, WORK, read_rows, slide
from shapely.geometry import shape

REVIEW = DEST / "review"
TARGETS = {
    "priority": "priority_pdpn",
    "finalnerve": "nerve",
    "finalcollagen": "collagen",
    "old": "v32_pdpn",
    "approved": "approved",
    "final": "pdpn",
    "old31": "v32_cd31",
    "final31": "cd31",
    "add31": "cd31_added",
    "old34": "v32_cd34",
    "final34": "cd34",
    "add34": "cd34_added",
}
GREEN, BLUE, GOLD = (113, 255, 124), (104, 205, 255), (255, 206, 65)


def table(path, rows, sep=","):
    with path.open("w") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter=sep)
        writer.writeheader()
        writer.writerows(rows)


def landmarks(tag, meta):
    locs = dict(meta["fields"])
    if tag == "Aab_6450":
        with np.load(REVIEW_FIELDS / "Aab_6450_circle.npz") as archive:
            locs["Circled historical HLADR signal"] = archive["bounds"].tolist()
    if tag == "ND_6232":
        with np.load(REVIEW_FIELDS / "ND_6232_circles.npz") as archive:
            locs["Circled class boundaries"] = archive["bounds"].tolist()
        cfg = read(REVIEW_FIELDS / "ND_6232_field.json")
        locs["Submitted vessel field"] = [
            int(np.floor(cfg["x"])),
            int(np.floor(cfg["y"])),
            int(np.ceil(cfg["width"] / cfg["scale"])) + 1,
            int(np.ceil(cfg["height"] / cfg["scale"])) + 1,
        ]
        locs["Retained lymphatic signal"] = read(REVIEW_FIELDS / "ND_6232_retained.json")
    fields = read_rows(BASE / "review/fields.tsv", "\t")
    for row in fields:
        if row["donor"] != tag:
            continue
        box = [int(row[k]) for k in ("x", "y", "width", "height")]
        if row["view"] == "CD31 capillaries":
            locs["CD31 " + row["field"]] = box
        if row["field"] == "Shared CD31 and CD34":
            locs["CD31 and CD34 co-labeling"] = box
        if tag == "Aab_6450" and row["field"] == "Screenshot field":
            locs["Historical faint branch (HLADR)"] = box
        if tag == "Aab_6505" and row["field"] == "Large vessel wall":
            locs["Muscular vessel wall"] = box
        if tag == "ND_6356" and row["field"] == "Faint PDPN boundary":
            locs["Historical faint boundary (HLADR)"] = box
        if (
            tag == "Aab_6450"
            and row["view"] == "PDPN lymphatics"
            and row["field"] == "bright control"
        ):
            locs["Historical faint reference (HLADR)"] = box
    return locs


def trace_controls(tag, locs, planes, tif, raw):
    controls = []
    refs = Path("tmp/v29-source/scripts/uniform/faint_review_traces.csv")
    traced_fields = read_rows("output/v29-candidate/faint/fields.csv")
    verified_channels = {}
    hladr = None
    for r in read_rows(refs):
        if r["image"] != tag or r["target"] != "Lymphatic":
            continue
        field = next(
            f
            for f in traced_fields
            if all(f[k] == r[k] for k in ("image", "target", "stratum"))
        )
        # Old review fields from restored acquisitions may name the wrong band.
        # Compare the exact median-filtered classifier input at native resolution.
        reference_file = Path("output/v29-candidate/faint") / field["raw"].replace("_raw.png", "_input.ome.tif")
        if reference_file not in verified_channels:
            reference = tf.imread(reference_file)
            x, y = int(field["x_px"]), int(field["y_px"])
            halo = (len(reference) - 256) // 2
            central = reference[halo : halo + 256, halo : halo + 256]
            region = np.s_[y-1:y+257, x-1:x+257]
            def same(channel):
                return np.array_equal(cv.medianBlur(channel[region], 3)[1:-1, 1:-1], central)
            if same(raw):
                verified_channels[reference_file] = "PDPN"
            else:
                if hladr is None:
                    hladr = plane(tif, "HLADR")
                verified_channels[reference_file] = "HLADR" if same(hladr) else "unresolved"
        channel = verified_channels[reference_file]
        label = r["reference"] + " trace / " + r["stratum"]
        if channel != "PDPN":
            label = "Historical " + channel + " reference / " + label
        controls.append(
            (
                label,
                int(field["x_px"]),
                int(field["y_px"]),
                256,
                1,
                2,
                r["xy"],
            )
        )
    for r in read_rows("tmp/v31-lymphatics/profiles.csv"):
        if r["donor"] == tag:
            controls.append(
                (
                    "muscular wall trace",
                    int(r["cx"]) - 256,
                    int(r["cy"]) - 256,
                    512,
                    2,
                    15,
                    r["wall_trace"],
                )
            )
    rows = []
    for name, x, y, size, scale, width, xy in controls:
        line = np.zeros((size, size), "uint8")
        points = np.array([list(map(int, p.split())) for p in xy.split("|")]) * scale
        cv.polylines(line, [points], False, 1, width)
        rows.append(
            {
                "donor": tag,
                "control": name,
                "x": x,
                "y": y,
                "width": size,
                "height": size,
                "pixels": int(line.sum()),
                **{
                    key: int((line & planes[key][y : y + size, x : x + size]).sum())
                    for key in ("old", "approved", "final")
                },
            }
        )
    for name in (
        "Historical faint branch (HLADR)",
        "Muscular vessel wall",
        "Historical faint boundary (HLADR)",
    ):
        if name in locs:
            x, y, w, h = locs[name]
            rows.append(
                {
                    "donor": tag,
                    "control": name + " whole field",
                    "x": x,
                    "y": y,
                    "width": w,
                    "height": h,
                    "pixels": w * h,
                    **{
                        key: int(planes[key][y : y + h, x : x + w].sum())
                        for key in ("old", "approved", "final")
                    },
                }
            )
    return rows


def one(entry):
    tag = entry["imageName"]
    folder = WORK / tag
    inputs = REVIEW / "inputs" / tag
    dst = REVIEW / "comparisons" / tag
    dst.mkdir(parents=True, exist_ok=True)
    if tag == "ND_6232":
        from circled_structures import audit_field
        from submitted_field import save_views

        audit_field(
            REVIEW_FIELDS / "ND_6232_circles.npz",
            folder,
            slide(entry),
            inputs,
            dst / "circled",
        )

        submitted = dst / "submitted"
        submitted.mkdir(exist_ok=True)
        for key in ("field", "traces", "overview"):
            shutil.copy2(
                REVIEW_FIELDS / (tag + "_" + key + ".json"), submitted / (key + ".json")
            )
        save_views(submitted, folder, slide(entry))
    meta = read(folder / "metrics.json")
    locs = landmarks(tag, meta)
    old_fields = [
        r for r in read_rows(BASE / "review/fields.tsv", "\t") if r["donor"] == tag
    ]
    positions = list(
        dict.fromkeys(
            [tuple(v) for v in locs.values()]
            + [
                tuple(int(r[k]) for k in ("x", "y", "width", "height"))
                for r in old_fields
            ]
        )
    )
    tiles = [
        {"x": x, "y": y, "width": w, "height": h, "tile": str(i)}
        for i, (x, y, w, h) in enumerate(positions)
    ]
    write(dst / "fields.json", tiles)
    for t in tiles:
        (dst / t["tile"]).mkdir(exist_ok=True)
    planes = {}
    for label, filename in TARGETS.items():
        root = inputs if filename.startswith("v32_") else folder
        mask = tf.imread(root / (filename + ".tif")).astype("uint8")
        if label in ("old", "approved", "final"):
            planes[label] = mask
        color = (
            BLUE
            if label.startswith("old")
            else GOLD
            if label in ("approved", "add31", "add34")
            else GREEN
        )
        for t in tiles:
            x, y, w, h = [t[k] for k in ("x", "y", "width", "height")]
            x0, y0 = max(0, x - 1), max(0, y - 1)
            patch = mask[y0 : y + h + 1, x0 : x + w + 1]
            edge = (
                patch
                if label.startswith("add")
                else patch
                - cv.erode(patch, cv.getStructuringElement(cv.MORPH_CROSS, (3, 3)))
            )
            edge = edge[y - y0 : y - y0 + h, x - x0 : x - x0 + w]
            rgba = np.zeros((h, w, 4), "uint8")
            rgba[edge > 0] = [*color, 255]
            Image.fromarray(rgba).save(dst / t["tile"] / (label + ".png"))
    with tf.TiffFile(slide(entry)) as tif:
        raw = plane(tif, "PDPN")
        controls = trace_controls(tag, locs, planes, tif, raw)
    for kind in ("Largest removed PDPN area", "Retained lymphatic signal"):
        x, y, w, h = locs[kind]
        controls.append(
            dict(
                donor=tag,
                control=kind,
                x=x,
                y=y,
                width=w,
                height=h,
                pixels=w * h,
                **{
                    key: int(v[y : y + h, x : x + w].sum()) for key, v in planes.items()
                },
            )
        )
    focus = {
        "Aab_6450": "Historical faint branch (HLADR)",
        "Aab_6505": "Muscular vessel wall",
        "ND_6356": "Historical faint boundary (HLADR)",
    }.get(tag, "Largest removed PDPN area")
    if tag == "Aab_6450":
        from circled_structures import audit_aab_circle

        with tf.TiffFile(slide(entry)) as tif:
            historical = plane(tif, "HLADR")
        audit_aab_circle(REVIEW_FIELDS / "Aab_6450_circle.npz", folder, inputs, dst / "circled", raw, historical)
        del historical
        focus = "Circled historical HLADR signal"
    examples = [focus, "Retained lymphatic signal"]
    sheet = Image.new("RGB", (4 * 256, 2 * 286 + 30), (15, 19, 23))
    pen = ImageDraw.Draw(sheet)
    pen.text(
        (6, 6), tag + "   |   PDPN   |   matched display within each row", fill="white"
    )
    for row, field in enumerate(examples):
        x, y, w, h = locs[field]
        patch = raw[y : y + h, x : x + w]
        ceiling = max(1, float(np.percentile(patch, 99.7)))
        gray = (np.minimum(patch / ceiling, 1) ** 0.7 * 210).astype("uint8")
        for col, (key, label) in enumerate(
            [
                (None, "Raw"),
                ("old", "v32"),
                ("approved", "Approved gated"),
                ("final", "v33"),
            ]
        ):
            img = Image.fromarray(gray).convert("RGB")
            if key:
                tile = positions.index((x, y, w, h))
                overlay = Image.open(dst / str(tile) / (key + ".png"))
                img.paste(overlay, mask=overlay.getchannel("A"))
            img.thumbnail((256, 256))
            top = 28 + row * 286
            sheet.paste(img, (256 * col, top))
            pen.text((256 * col + 4, top + 258), label, fill="white")
        pen.text((5, top + 272), f"{field}   ({x}, {y})", fill=(200, 207, 213))
    sheet.save(dst / "preview.jpg", quality=93)
    # Acquisition-center areas make consecutive stages comparable. The original
    # gate used its separately reported inclusive measurement raster.
    classified = np.zeros(raw.shape, bool)
    for f in read(folder / "classified.geojson")["features"]:
        paint_native(classified, shape(f["geometry"]))
    tissue = cv.imread(str(inputs / "tissue.png"), 0) > 0
    classified &= tissue
    for t in tiles:
        x, y, w, h = [t[k] for k in ("x", "y", "width", "height")]
        x0, y0 = max(0, x - 1), max(0, y - 1)
        patch = classified[y0 : y + h + 1, x0 : x + w + 1].astype("uint8")
        edge = patch - cv.erode(patch, cv.getStructuringElement(cv.MORPH_CROSS, (3, 3)))
        edge = edge[y - y0 : y - y0 + h, x - x0 : x - x0 + w]
        rgba = np.zeros((h, w, 4), "uint8")
        rgba[edge > 0] = [*GOLD, 255]
        Image.fromarray(rgba).save(dst / t["tile"] / "classified.png")
    old = planes["old"].astype(bool)
    stage_counts = {
        "classified_native_pixels": int(classified.sum()),
        "v32_pixels_outside_rebuilt_classifier": int((old & ~classified).sum()),
        "v32_pixels_lost_at_initial_gate": int(
            (old & classified & ~planes["approved"].astype(bool)).sum()
        ),
    }
    write(dst / "classification_areas.json", stage_counts)
    return (
        [
            {
                "donor": tag,
                "view": "v33 review",
                "field": k,
                "x": x,
                "y": y,
                "width": w,
                "height": h,
            }
            for k, (x, y, w, h) in locs.items()
        ],
        controls,
    )


def install_scripts():
    scripts = DEST / "scripts"
    shutil.copy2(
        SOURCE / "comparison.groovy", scripts / "Compare review outlines.groovy"
    )
    shutil.copy2(
        SOURCE / "rerun.groovy", scripts / "Create native structure objects.groovy"
    )
    shutil.copy2(
        SOURCE / "review_field.groovy", scripts / "Review submitted vessel field.groovy"
    )
    nav = (
        (BASE / "scripts/Go to review field.groovy")
        .read_text()
        .replace(
            "Nerve and endothelium / Class boundary",
            "v33 review / Largest removed PDPN area",
        )
    )
    (scripts / "Go to review field.groovy").write_text(nav)
    for name in ("Choose overlays.groovy", "Inspect class boundary.groovy"):
        s = (BASE / "scripts" / name).read_text()
        s = s.replace(
            "def viewer=gui.viewer, project=gui.project",
            "def viewer=gui.viewer\n    def project=gui.project",
        )
        line = "def viewer=gui.viewer"
        # Both scripts can return to the standard hierarchy view in one action.
        s = s.replace(
            line,
            line
            + "\n    def comparison=viewer.view.properties.remove('islet.v33.fieldOverlay')\n    if(comparison!=null){\n        viewer.imageDataProperty().removeListener(comparison)\n        viewer.customOverlayLayers.remove(comparison)\n    }",
        )
        (scripts / name).write_text(s)


if __name__ == "__main__":
    cv.setNumThreads(1)
    install_scripts()
    old = read_rows(BASE / "review/fields.tsv", "\t")
    all_fields, all_controls = [], []
    with ThreadPoolExecutor(4) as pool:
        for fields, controls in pool.map(one, read(DEST / "project.qpproj")["images"]):
            all_fields.extend(fields)
            all_controls.extend(controls)
    table(REVIEW / "fields.tsv", all_fields + old, "\t")
    table(REVIEW / "pdpn_controls.csv", all_controls)
