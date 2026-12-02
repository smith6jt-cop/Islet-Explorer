"""Measure saved structure changes on the registered, circled ND_6232 field."""

import cv2 as cv
import numpy as np
import tifffile as tf
from approved_pdpn import plane, read, write
from PIL import Image, ImageDraw
from submitted_field import outline, rows


def audit_field(reference, work, slide, inputs, destination):
    destination.mkdir(parents=True, exist_ok=True)
    with np.load(reference) as archive:
        prior = dict(archive)
    x, y, w, h = map(int, prior.pop("bounds"))
    x0, y0, scale, correlation = prior.pop("registration").tolist()
    roi = np.s_[y : y + h, x : x + w]

    def mask(key):
        return tf.imread(work / (key + ".tif"))[roi] > 0

    names = {
        "pdpn": "PDPN",
        "cd31": "CD31",
        "cd34": "CD34",
        "nerve": "B3TUBB",
        "collagen": "ColIV",
    }
    final = {k: mask(k) for k in names}
    relinquished = mask("priority_pdpn")
    tissue = cv.imread(str(inputs / "tissue.png"), 0)[roi] > 0
    records = []
    for name in ("left", "right"):
        sample = prior[name] > 0
        records.append(
            {
                "circle": name,
                "white_pixels": int(sample.sum()),
                "inside_reviewed_tissue": int((sample & tissue).sum()),
                "prior_lymphatic": int((sample & prior["pdpn"]).sum()),
                "current_lymphatic": int((sample & final["pdpn"]).sum()),
                "missed_inside_tissue": int((sample & tissue & ~final["pdpn"]).sum()),
                "inside_prior_wall_envelope": int((sample & prior["wall"]).sum()),
                "in_saved_CD34_before": int((sample & prior["cd34"]).sum()),
            }
        )
    rows(destination / "circle_counts.csv", records)
    write(
        destination / "registration.json",
        {
            "donor": "ND_6232",
            "native_bounds": [x, y, w, h],
            "screen_origin_native": [x0, y0],
            "display_pixels_per_native_pixel": scale,
            "masked_PDPN_correlation": correlation,
            "sample": "White screenshot pixels resampled at native centers in the inner 89% of each marked ellipse. Each RGB channel exceeds 180/255, with channel range below 45.",
        },
    )
    sheet = Image.new("RGB", (3 * 360, len(names) * 293 + 29), (18, 21, 24))
    pen = ImageDraw.Draw(sheet)
    for j, label in enumerate(
        ("Raw marker", "Previous saved outlines", "Revised v33 outlines")
    ):
        pen.text((j * 360 + 6, 7), label, fill="white")
    measurements = []
    with tf.TiffFile(slide) as tif:
        for i, (key, marker) in enumerate(names.items()):
            raw = cv.medianBlur(plane(tif, marker)[roi].copy(), 3)
            threshold = np.percentile(raw, 99)
            ref = (raw > threshold) & tissue
            before = prior[key] > 0
            after = final[key]
            measurements.append(
                {
                    "marker": marker,
                    "raw_p99": float(threshold),
                    "bright_tissue_pixels": int(ref.sum()),
                    "previous": int((ref & before).sum()),
                    "current": int((ref & after).sum()),
                    "gained": int((ref & after & ~before).sum()),
                    "lost": int((ref & before & ~after).sum()),
                    "CD34_priority_pixels_in_bright_set": int(
                        (ref & relinquished).sum()
                    ),
                }
            )
            gray = (
                np.clip(raw / max(1, np.percentile(raw, 99.6)), 0, 1) ** 0.70 * 235
            ).astype("uint8")
            for j, layer in enumerate((None, before, after)):
                rgb = np.repeat(gray[:, :, None], 3, axis=2)
                if layer is not None:
                    rgb[outline(layer) > 0] = (
                        (120, 201, 255) if j == 1 else (56, 254, 117)
                    )
                img = Image.fromarray(rgb).resize((360, 268), Image.Resampling.LANCZOS)
                sheet.paste(img, (j * 360, 29 + i * 293))
            pen.text((6, 29 + i * 293 + 270), marker, fill="white")
    rows(destination / "bright_field_coverage.csv", measurements)
    sheet.save(destination / "five_class_comparison.jpg", quality=93)


def audit_aab_circle(reference, work, inputs, destination, raw, historical):
    """Check the historical bright screenshot positions on the two verified acquisition planes."""
    destination.mkdir(exist_ok=True)
    with np.load(reference) as archive:
        x, y, w, h = map(int, archive["bounds"])
        sample = archive["sample"]
        ellipse = archive["ellipse"]
    box = np.s_[y : y + h, x : x + w]
    pdpn = raw[box]
    hladr = historical[box]
    final = tf.imread(work / "pdpn.tif")[box] > 0
    filtered = tf.imread(work / "filtered.ome.tif")[box]
    level = read(inputs / "approved.json")["level"]
    records = []
    for name, mask in [
        ("Historical bright HLADR screenshot pixels", sample),
        (
            "Acquisition PDPN above donor level in ellipse",
            ellipse & (filtered >= level),
        ),
    ]:
        records.append(
            dict(
                source=name,
                native_pixels=int(mask.sum()),
                final_lymphatic=int((mask & final).sum()),
                median_raw_PDPN=float(np.median(pdpn[mask])) if mask.any() else None,
                median_raw_HLADR=float(np.median(hladr[mask])) if mask.any() else None,
            )
        )
    rows(destination / "circle_counts.csv", records)
    write(
        destination / "registration.json",
        dict(
            native_bounds=[x, y, w, h],
            historical_screenshot_antigen="HLADR",
            PDPN_level=level,
            original_bright_pixels_meeting_PDPN_level=int(
                (sample & (filtered >= level)).sum()
            ),
        ),
    )
    sheet = Image.new("RGB", (w * 6, h * 2 + 26), (20, 20, 20))
    for i, (title, a, layer) in enumerate(
        [
            ("Acquisition HLADR", hladr, None),
            ("Acquisition PDPN", pdpn, None),
            ("PDPN and final lymphatic", pdpn, final),
        ]
    ):
        lo, hi = np.percentile(a[ellipse], [5, 99.7])
        gray = np.uint8(np.clip((a - lo) / max(1, hi - lo), 0, 1) * 255)
        rgb = np.repeat(gray[:, :, None], 3, axis=2)
        if layer is not None:
            rgb[outline(layer) > 0] = (50, 255, 72)
        sheet.paste(
            Image.fromarray(rgb).resize((2 * w, 2 * h), Image.Resampling.NEAREST),
            (2 * w * i, 26),
        )
        ImageDraw.Draw(sheet).text((2 * w * i + 5, 6), title, fill="white")
    sheet.save(destination / "comparison.png")
