"""Measure the visible strands and render registered QuPath comparison tiles."""

import argparse
import csv
import json
from pathlib import Path
from xml.etree import ElementTree

import cv2 as cv
import numpy as np
import tifffile as tf
from PIL import Image, ImageDraw, ImageFont

COLORS = {
    "before_extension": (79, 210, 255),
    "before_normalization": (102, 208, 255),
    "removed": (255, 100, 170),
    "priority": (255, 201, 67),
    "final": (87, 255, 126),
    "added": (255, 201, 67),
    "competition": (222, 111, 235),
}
KERNEL = cv.getStructuringElement(cv.MORPH_ELLIPSE, (5, 5))


def points(vertices, scale, offset):
    xy = np.asarray(vertices) / scale + offset
    arc = np.r_[0, np.cumsum(np.hypot(*np.diff(xy, axis=0).T))]
    series = np.arange(0, arc[-1], 1.0)
    return (
        np.stack([np.interp(series, arc, xy[:, i]) for i in (0, 1)], axis=-1)
        .round()
        .astype(int)
    )


def rows(path, values):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(values[0]))
        writer.writeheader()
        writer.writerows(values)


def outline(mask):
    u = mask.astype("uint8")
    return u - cv.erode(u, cv.getStructuringElement(cv.MORPH_CROSS, (3, 3)))


def overview_samples(vertices, filtered):
    # Vertices were traced on the raw overview crops. Sample every two native
    # pixels and snap across the strand within ten pixels using smoothed PDPN.
    vertices = np.asarray(vertices)
    arc = np.r_[0, np.cumsum(np.hypot(*np.diff(vertices, axis=0).T))]
    distance = np.arange(0, arc[-1], 2)
    xy = np.column_stack([np.interp(distance, arc, axis) for axis in vertices.T])
    tangent = np.gradient(xy, axis=0)
    normal = tangent[:, ::-1] * (-1, 1) / np.linalg.norm(tangent, axis=1)[:, None]
    offsets = np.arange(-10, 11)
    locations = np.rint(
        xy[:, None, :] + normal[:, None, :] * offsets[None, :, None]
    ).astype(int)
    signal = cv.GaussianBlur(filtered, (0, 0), 2)
    scores = signal[locations[:, :, 1], locations[:, :, 0]] / (
        1 + np.abs(offsets) * 0.02
    )
    return locations[np.arange(len(xy)), np.argmax(scores, axis=1)]


def save_views(review, work, slide):
    review.mkdir(parents=True, exist_ok=True)

    def mask(key):
        return tf.imread(work / (key + ".tif")) > 0

    cfg = json.loads((review / "field.json").read_text())
    traces = json.loads((review / "traces.json").read_text())
    final = tf.imread(work / "pdpn.tif") > 0
    initial = mask("before_extension")
    base = mask("before_normalization")
    normalized = tf.imread(work / "local_signal.tif")
    overview = json.loads((review / "overview.json").read_text())
    competition = mask("competition")
    added = final & ~base
    panels = {
        "before_extension": initial,
        "before_normalization": base,
        "removed": base & ~final,
        "final": final,
        "added": added,
        "competition": competition,
        "priority": mask("priority_pdpn"),
    }
    with tf.TiffFile(slide) as t:
        channels = [
            c.get("Name")
            for c in ElementTree.fromstring(t.ome_metadata).findall(".//{*}Channel")
        ]
        pdpn = t.series[0].pages[channels.index("PDPN")].asarray()
    x, y = cfg["x"], cfg["y"]
    scale = cfg["scale"]
    all_points = {k: points(v, scale, [x, y]) for k, v in traces["screenshot"].items()}
    all_points.update(
        {
            k: points(v["points"], 1, v["origin"])
            for k, v in traces["independent"].items()
        }
    )
    hits = [cv.dilate(m.astype("uint8"), KERNEL) for m in (base, final)]
    metrics = []
    for key, xy in all_points.items():
        index = (xy[:, 1], xy[:, 0])
        metrics.append(
            {
                "trace": key,
                "field": "submitted" if key in traces["screenshot"] else "independent",
                "native_length_samples": len(xy),
                "before_hits": int(hits[0][index].sum()),
                "v33_hits": int(hits[1][index].sum()),
                "samples_in_competition_veto": int(competition[index].sum()),
            }
        )
    rows(review / "trace_coverage.csv", metrics)
    overview_metrics = []
    tolerance = cv.getStructuringElement(cv.MORPH_ELLIPSE, (11, 11))
    for name, field in overview["fields"].items():
        if "vertices" not in field:
            continue
        fx, fy, width, height = field["bounds"]
        region = np.s_[fy : fy + height, fx : fx + width]
        xy = overview_samples(field["vertices"], cv.medianBlur(pdpn[region], 3))
        index = xy[:, 1], xy[:, 0]
        overview_metrics.append(
            {
                "field": name,
                "samples": len(xy),
                "before_hits": int(
                    cv.dilate(base[region].astype("uint8"), tolerance)[index].sum()
                ),
                "v33_hits": int(
                    cv.dilate(final[region].astype("uint8"), tolerance)[index].sum()
                ),
                "samples_in_competition": int(competition[region][index].sum()),
            }
        )
    rows(review / "overview_trace_coverage.csv", overview_metrics)
    fields = {
        "Submitted vessel field": [
            int(np.floor(x)),
            int(np.floor(y)),
            int(np.ceil(cfg["width"] / scale)) + 1,
            int(np.ceil(cfg["height"] / scale)) + 1,
        ],
        "Retained vessel field": [8505, 4625, 256, 256],
        "Second vessel field": [5130, 7272, 256, 256],
        "Designated background": [9408, 4768, 256, 256],
        "v32 diffuse overcall": [5328, 4341, 256, 256],
        "Muscular wall control": [9644, 3748, 512, 512],
    }

    def peak(m):
        counts = cv.boxFilter(
            m.astype("uint8"),
            cv.CV_32S,
            (256, 256),
            anchor=(0, 0),
            normalize=False,
            borderType=cv.BORDER_CONSTANT,
        )
        row, col = np.unravel_index(
            np.argmax(counts[:-255, :-255]), (m.shape[0] - 255, m.shape[1] - 255)
        )
        return [int(col), int(row), 256, 256]

    fields.update({name: field["bounds"] for name, field in overview["fields"].items()})
    from prepare_review import REVIEW_FIELDS

    with np.load(REVIEW_FIELDS / "ND_6232_circles.npz") as boundary:
        fields["Circled class boundaries"] = boundary["bounds"].tolist()
    fields["Largest removed area after normalization"] = peak(base & ~final)
    fields["Largest added area"] = peak(added)
    n, ids = cv.connectedComponents(final.astype("uint8"), connectivity=4)
    anchored = np.zeros(n, bool)
    anchored[np.unique(ids[base])] = True
    fields["Newly detected structure"] = peak(final & ~anchored[ids])
    del ids
    comparison = review / "comparisons"
    comparison.mkdir(exist_ok=True)
    locations = []
    counts = []
    for i, (name, (fx, fy, width, height)) in enumerate(fields.items()):
        tile = comparison / str(i)
        tile.mkdir(exist_ok=True)
        locations.append(
            {
                "name": name,
                "x": fx,
                "y": fy,
                "width": width,
                "height": height,
                "tile": str(i),
            }
        )
        region = np.s_[fy : fy + height, fx : fx + width]
        counts.append(
            {
                "field": name,
                "x": fx,
                "y": fy,
                "width": width,
                "height": height,
                "before_pixels": int(base[region].sum()),
                "v33_pixels": int(final[region].sum()),
                "added_pixels": int(added[region].sum()),
                "removed_pixels": int((base[region] & ~final[region]).sum()),
            }
        )
        Image.fromarray(normalized[region]).convert("RGBA").save(
            tile / "normalized.png"
        )
        for key, binary in panels.items():
            h = 1
            x0, y0 = max(0, fx - h), max(0, fy - h)
            patch = binary[y0 : fy + height + h, x0 : fx + width + h]
            edge = outline(patch)
            crop = np.s_[fy - y0 : fy - y0 + height, fx - x0 : fx - x0 + width]
            rgba = np.zeros((height, width, 4), "uint8")
            if key in (
                "added",
                "removed",
                "competition",
                "priority",
            ):
                rgba[patch[crop]] = (*COLORS[key], 135 if key == "added" else 85)
            rgba[edge[crop] > 0] = (*COLORS[key], 255)
            Image.fromarray(rgba).save(tile / (key + ".png"))
    (comparison / "fields.json").write_text(json.dumps(locations, indent=2) + "\n")
    rows(review / "field_changes.csv", counts)
    font = ImageFont.truetype("/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf", 17)
    bold = ImageFont.truetype(
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf", 20
    )
    # Show the vessel-bearing part of the submitted field at native sampling.
    rx, ry = round(x + 95 / scale), round(y + 33 / scale)
    width, height = round(435 / scale), round(405 / scale)
    reg = np.s_[ry : ry + height, rx : rx + width]
    peak_intensity = np.percentile(pdpn[reg], 99.8)
    gray = (np.clip(pdpn[reg] / peak_intensity, 0, 1) ** 0.66 * 230).astype("uint8")
    sheet = Image.new("RGB", (width * 3 + 8, 84 + height), (17, 22, 28))
    draw = ImageDraw.Draw(sheet)
    draw.text(
        (10, 6),
        "ND_6232  |  Detail from the submitted vessel field",
        font=bold,
        fill="white",
    )
    for j, (name, key) in enumerate(
        [
            ("Raw PDPN", None),
            ("Before local normalization", "before_normalization"),
            ("Current v33 outlines", "final"),
        ]
    ):
        rgb = np.repeat(gray[:, :, None], 3, axis=2)
        if key:
            rgb[outline(panels[key][reg]) > 0] = COLORS[key]
        xx = j * (width + 4)
        draw.text((xx + 10, 50), name, font=font, fill=COLORS.get(key, "white"))
        sheet.paste(Image.fromarray(rgb), (xx, 80))
    sheet.save(review / "submitted_field_comparison.png")
    sheet = Image.new("RGB", (4 * 256, ((len(locations) + 3) // 4) * 292), (17, 22, 28))
    draw = ImageDraw.Draw(sheet)
    for i, row in enumerate(locations):
        xx, yy, ww, hh = [row[k] for k in ("x", "y", "width", "height")]
        roi = np.s_[yy : yy + hh, xx : xx + ww]
        raw = pdpn[roi]
        u = (
            np.clip(raw / max(1, np.percentile(raw, 99.7)), 0, 1) ** 0.66 * 230
        ).astype("uint8")
        rgb = np.repeat(u[:, :, None], 3, axis=2)
        rgb[outline(base[roi]) > 0] = COLORS["before_normalization"]
        rgb[outline(base[roi] & ~final[roi]) > 0] = COLORS["removed"]
        rgb[outline(added[roi]) > 0] = COLORS["added"]
        px, py = (i % 4) * 256, (i // 4) * 292
        pic = Image.fromarray(rgb)
        pic.thumbnail((256, 256))
        sheet.paste(pic, (px, py))
        draw.text((px + 4, py + 258), row["name"], fill="white")
        draw.text(
            (px + 4, py + 273),
            f"+{counts[i]['added_pixels']:,} / -{counts[i]['removed_pixels']:,} pixels",
            fill=(235, 198, 98),
        )
    sheet.save(review / "control_fields.jpg", quality=92)
    names = [
        "Overview central structure",
        "Overview lower strand",
        "Overview speckled background",
    ]
    sheet = Image.new("RGB", (4 * 310, len(names) * 342 + 34), (17, 22, 28))
    draw = ImageDraw.Draw(sheet)
    for j, title in enumerate(
        [
            "Raw PDPN",
            "Local background corrected",
            "Before local normalization",
            "Current v33 outlines",
        ]
    ):
        draw.text((j * 310 + 6, 6), title, font=font, fill="white")
    for i, name in enumerate(names):
        fx, fy, ww, hh = fields[name]
        roi = np.s_[fy : fy + hh, fx : fx + ww]
        raw = cv.medianBlur(pdpn[roi], 3)
        low, high = np.percentile(raw, [5, 99.8])
        gray = (
            np.clip((raw.astype("float32") - low) / max(1, high - low), 0, 1) ** 0.65
            * 225
        ).astype("uint8")
        for j, key in enumerate((None, "normalized", "before_normalization", "final")):
            rgb = np.repeat(
                (normalized[roi] if key == "normalized" else gray)[:, :, None],
                3,
                axis=2,
            )
            if key in ("before_normalization", "final"):
                edge = cv.dilate(outline(panels[key][roi]), np.ones((3, 3), "uint8"))
                rgb[edge > 0] = COLORS[key]
            thumb = Image.fromarray(rgb).resize((310, 310), Image.Resampling.LANCZOS)
            sheet.paste(thumb, (j * 310, 34 + i * 342))
        draw.text((6, 34 + i * 342 + 311), name, font=font, fill="white")
    sheet.save(review / "overview_comparison.jpg", quality=94)
    return metrics, counts


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    for k in ("review", "work", "slide"):
        p.add_argument(k, type=Path)
    a = p.parse_args()
    print(save_views(a.review, a.work, a.slide))
