"""Replay the archived filtered QuPath classifier and its object-level gate."""

import hashlib
import json
import os
import subprocess
from xml.etree import ElementTree

import cv2 as cv
import numpy as np
import shapely
import tifffile as tf
from shapely.geometry import shape


def read(path):
    return json.loads(path.read_text())


def write(path, obj):
    path.write_text(json.dumps(obj, indent=2) + "\n")


def geometry_id(geom):
    return hashlib.sha256(shapely.normalize(geom).wkb).hexdigest()


def plane(tif, name):
    pixels = ElementTree.fromstring(tif.ome_metadata).find(".//{*}Pixels")
    names = [ch.get("Name") for ch in pixels.findall("{*}Channel")]
    return tif.series[0].pages[names.index(name)].asarray(maxworkers=2)


def qupath(executable, script, args, log):
    cmd = [executable, "script"]
    for a in args:
        cmd.extend(["-a", str(a)])
    env = os.environ.copy()
    env.pop("_JPACKAGE_LAUNCHER", None)
    env["JAVA_TOOL_OPTIONS"] = "-Xmx14g -XX:ActiveProcessorCount=5"
    with log.open("w") as stream:
        subprocess.run(
            [*cmd, str(script)],
            stdout=stream,
            stderr=subprocess.STDOUT,
            check=True,
            env=env,
        )


def classify(slide, inputs, method, out):
    cfg = read(inputs / "approved.json")
    model = method / "Lymphatics.json"
    if hashlib.sha256(model.read_bytes()).hexdigest() != cfg["classifier_sha256"]:
        raise ValueError("Classifier differs from approved model")
    if (
        hashlib.sha256((inputs / "tissue.geojson").read_bytes()).hexdigest()
        != cfg["tissue_sha256"]
    ):
        raise ValueError("Classifier Tissue differs from archive")
    with tf.TiffFile(slide) as tif:
        filtered = cv.medianBlur(plane(tif, "PDPN"), 3)
    if (
        hashlib.sha256(filtered.astype("<u2", copy=False)).hexdigest()
        != cfg["filtered_sha256"]
    ):
        raise ValueError("Filtered native plane differs from approved PDPN")
    tf.imwrite(
        out / "filtered.ome.tif",
        filtered,
        tile=(512, 512),
        metadata={
            "axes": "YX",
            "Channel": {"Name": ["PDPN"]},
            "PhysicalSizeX": 0.3774,
            "PhysicalSizeY": 0.3774,
            "PhysicalSizeXUnit": "µm",
            "PhysicalSizeYUnit": "µm",
        },
    )
    qupath(
        read(method / "runtime.json")["qupath"],
        method / "classify.groovy",
        [out, method, inputs],
        out / "classifier.log",
    )


def paint_archived(image, rings, value):
    # Historical gate measures on OpenCV's inclusive 1/16-pixel raster.
    rings = [np.asarray(r) for r in rings]
    x, y = np.maximum(np.floor(rings[0].min(axis=0)).astype(int) - 1, 0)
    r, b = np.minimum(np.ceil(rings[0].max(axis=0)).astype(int) + 2, image.shape[::-1])
    if r <= x or b <= y:
        return
    poly = [np.round((ring - [x, y]) * 16).astype("int32") for ring in rings]
    tile = np.zeros((b - y, r - x), "uint8")
    cv.fillPoly(tile, poly[:1], 1, shift=4)
    if len(poly) > 1:
        cv.fillPoly(tile, poly[1:], 0, shift=4)
    image[y:b, x:r][tile > 0] = value


def paint_native(image, geom):
    # Sample the classifier polygon at acquisition pixel centers, as in QuPath.
    x, y, r, b = geom.bounds
    x, y = max(0, int(np.floor(x))), max(0, int(np.floor(y)))
    r, b = min(image.shape[1], int(np.ceil(r))), min(image.shape[0], int(np.ceil(b)))
    shapely.prepare(geom)
    for top in range(y, b, 128):
        rows = np.arange(top, min(b, top + 128))[:, None] + 0.5
        image[top : top + len(rows), x:r] |= shapely.intersects_xy(
            geom, np.arange(x, r) + 0.5, rows
        )


def approved(inputs, out):
    cfg = read(inputs / "approved.json")
    detected = [f["geometry"] for f in read(out / "classified.geojson")["features"]]
    geometries = {geometry_id(shape(g)): g for g in detected}
    order = cfg["classified_geometry_ids"]
    if len(detected) != len(order) or set(geometries) != set(order):
        raise ValueError(
            f"{inputs.name}: classified geometry differs from archive ({len(detected)} vs {len(order)})"
        )
    pdpn = tf.imread(out / "filtered.ome.tif")
    tissue = np.zeros(pdpn.shape, "uint8")
    for f in read(inputs / "tissue.geojson")["features"]:
        if f["properties"]["classification"]["name"] == "Tissue":
            g = f["geometry"]
            for p in (
                g["coordinates"] if g["type"] == "MultiPolygon" else [g["coordinates"]]
            ):
                paint_archived(tissue, p, 1)
    labels = np.zeros(pdpn.shape, "int32")
    for i, key in enumerate(order, 1):
        paint_archived(labels, geometries[key]["coordinates"], i)
    labels[tissue == 0] = 0
    # Restrict bincount to the small set of foreground pixels.
    fg = labels > 0
    ids = labels[fg]
    sizes = np.bincount(ids, minlength=len(order) + 1)[1:]
    sums = np.bincount(ids, weights=pdpn[fg], minlength=len(order) + 1)[1:]
    kept = (sizes * 0.3774**2 >= 4) & (sums >= cfg["level"] * sizes)
    keys = [k for k, yes in zip(order, kept) if yes]
    if sorted(keys) != sorted(cfg["gated_geometry_ids"]):
        raise ValueError(
            f"{inputs.name}: donor gate differs from archived object selection"
        )
    mask = np.zeros(pdpn.shape, bool)
    for key in keys:
        paint_native(mask, shape(geometries[key]))
    return (
        mask,
        pdpn,
        {
            "classified": {
                "objects": len(order),
                "pixels": int(sizes.sum()),
                "area_um2": float(sizes.sum() * 0.3774**2),
            },
            "gated": {
                "objects": len(keys),
                "pixels": int(sizes[kept].sum()),
                "area_um2": float(sizes[kept].sum() * 0.3774**2),
            },
            "archive_geometry_equal": cfg.get("baseline_kind") != "physical_acquisition",
            "reference_geometry_equal": True,
            "baseline_kind": cfg.get("baseline_kind", "approved_archive"),
            "level": cfg["level"],
        },
    )
