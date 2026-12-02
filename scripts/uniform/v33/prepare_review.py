"""Prepare the separate v33 project using the reviewed v32 inputs and approved archive."""

import csv
import hashlib
import os
import sys
import shutil
import time
from pathlib import Path
from urllib.parse import unquote, urlparse

import cv2 as cv
import tifffile as tf
from approved_pdpn import geometry_id, qupath, read, write
from shapely.geometry import shape

DEV = Path("data/development").resolve()
BASE = DEV / "qupath-review-v32-native"
DEST = DEV / "qupath-review-v33-native"
ARCHIVE_ROOT = Path(os.environ.get("V33_ARCHIVE_ROOT", Path.cwd())).resolve()
ARCHIVE = ARCHIVE_ROOT / "output/typing_20261030"
PYTHON = sys.executable
QUPATH = os.environ.get("V33_QUPATH", shutil.which("QuPath") or "QuPath")
WORK = Path("/tmp/qupath-v33-build")
SOURCE = Path(__file__).resolve().parent
REVIEW_FIELDS = DEV / "v33-pubapp-handoff/review_fields"


def read_rows(path, delimiter=","):
    with Path(path).open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def geometry_list(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Archive checksum mismatch " + str(path))
    return [geometry_id(shape(f["geometry"])) for f in read(path)["features"]]


def slide(entry):
    return Path(unquote(urlparse(entry["serverBuilder"]["uri"]).path))


def acquisition_rows():
    path = DEV / "physical-marker-measurements/channel_audit.json"
    return {r["image"]: r for r in read(path) if r["historical_PDPN_column"] == "HLADR"}


def setup():
    project = read(BASE / "project.qpproj")
    project["images"].sort(key=lambda e: e["imageName"] != "ND_6232")
    corrected = ARCHIVE_ROOT / "data/development/all-donor-20260921-restored"
    channel_names = read(corrected / "image_channels.json")["images"]
    physical = acquisition_rows()
    for entry in project["images"]:
        tag = entry["imageName"]
        if tag in physical:
            from physical_pdpn_baseline import corrected_ome

            image = corrected_ome(
                physical[tag], DEV / "physical-marker-measurements/images"
            )
            builder = entry["serverBuilder"]
            left, right = builder["metadata"]["channels"][8:10]
            if [left["name"], right["name"]] != ["HLADR", "PDPN"]:
                raise ValueError(f"{tag}: unrecognized v32 display metadata")
            left["name"], right["name"] = "PDPN", "HLADR"
            left["color"], right["color"] = right["color"], left["color"]
            builder["uri"] = image.as_uri()
        elif (
            corrected
            / "provenance/channel_identity_before"
            / str(int(entry["imageName"].split("_")[1]))
        ).is_dir():
            image = corrected / "images" / (entry["imageName"] + ".ome.tiff")
            builder = entry["serverBuilder"]
            names = channel_names[image.name]["channel_names"]
            for ch, name in zip(builder["metadata"]["channels"], names, strict=True):
                ch["name"] = name
            builder["uri"] = image.as_uri()
    project.update(
        uri=(DEST / "project.qpproj").as_uri(),
        createTimestamp=int(time.time() * 1000),
        modifyTimestamp=int(time.time() * 1000),
    )
    DEST.mkdir(exist_ok=True)
    write(DEST / "project.qpproj", project)
    shutil.copytree(BASE / "classifiers", DEST / "classifiers", dirs_exist_ok=True)
    shutil.copytree(BASE / "scripts", DEST / "scripts", dirs_exist_ok=True)
    review = DEST / "review"
    method = review / "method"
    method.mkdir(parents=True, exist_ok=True)
    for name in (
        "views.json",
        "fields.tsv",
        "protein_phenotype_rules.csv",
        "phenotype_levels.csv",
        "phenotype_differentiation_levels.csv",
        "single_class_changes.csv",
    ):
        shutil.copy2(BASE / "review" / name, review / name)
    # Both per-cell antigens used whole-cell peak_dense. Remap their entire calibration rows.
    phen = review / "phenotype_levels.csv"
    original = read_rows(phen)
    for row in original:
        if row["image"] in physical and row["marker"] in ("PDPN", "HLADR"):
            if (row["measurement"], row["method"]) != ("whole_cell", "peak_dense"):
                raise ValueError("Unexpected historical phenotype calibration")
            row["marker"] = {"HLADR": "PDPN", "PDPN": "HLADR"}[row["marker"]]
    with phen.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=original[0].keys())
        writer.writeheader()
        writer.writerows(original)
    for name in (
        "native_structure_objects.py",
        "native_structure_hierarchy.groovy",
        "native_mask_polygons.cpp",
        "polygonize",
    ):
        shutil.copy2(BASE / "review/method" / name, method / name)
    for name in (
        "classify.groovy",
        "approved_pdpn.py",
        "create_v33.py",
        "create_acquisition_objects.py",
        "sensitivity.py",
        "pdpn_extension.py",
        "local_pdpn.py",
        "structure_edges.py",
        "vessel_tracks.py",
        "pdpn_extension.json",
    ):
        shutil.copy2(SOURCE / name, method / name)
    write(method / "runtime.json", {"python": PYTHON, "qupath": QUPATH})
    return project


def donor(entry):
    tag = entry["imageName"]
    review = DEST / "review"
    inputs = review / "inputs" / tag
    inputs.mkdir(exist_ok=True, parents=True)
    old = BASE / "review"
    for name in ("nerve", "cd31", "cd34", "collagen", "tissue"):
        shutil.copy2(old / "inputs" / tag / (name + ".png"), inputs)
    rec = read(ARCHIVE / "lymphatic_despeckle_gate_v1/records" / (tag + ".json"))
    config = read(Path(rec["inputs"]["detection"]["config"]["path"]))
    write(inputs / "channel_checks.json", {"regions": config["checks"]})
    if not (review / "method/Lymphatics.json").exists():
        shutil.copy2(config["classifier"]["path"], review / "method/Lymphatics.json")
    shutil.copy2(config["tissue"]["path"], inputs / "tissue.geojson")
    old_meta = read(old / (tag + ".json"))
    write(
        inputs / "approved.json",
        {
            "level": rec["parameters"]["pdpn_level_raw"],
            "classifier_sha256": config["classifier"]["sha256"],
            "tissue_sha256": config["tissue"]["sha256"],
            "filtered_sha256": config["pdpn_raw"]["sha256"],
            "classified_geometry_ids": geometry_list(
                Path(rec["inputs"]["source_objects"]["path"]),
                rec["inputs"]["source_objects"]["sha256"],
            ),
            "gated_geometry_ids": geometry_list(
                Path(rec["output_path"]), rec["output_sha256"]
            ),
            "calibration": old_meta["calibration"],
            "corrected_pdpn_band": "all-donor-20260921-restored"
            in entry["serverBuilder"]["uri"],
            "pitch": old_meta["native_pitch_um"],
            "v32_layers": old_meta["layers"],
            "v32_objects": old_meta["objects"],
        },
    )
    if tag in acquisition_rows():
        from physical_pdpn_baseline import rebuild

        rebuild(
            acquisition_rows()[tag],
            inputs,
            review / "method",
            WORK / tag / "physical_reference",
        )
    # The existing v32 build cache is read only; the save step independently
    # rasterizes each v32 hierarchy to authenticate these comparison masks.
    keys = ("cd31", "cd34", "pdpn", "nerve", "collagen")
    cache = Path("/tmp/qupath-v32-work") / tag / "native"
    if all((cache / (key + ".tif")).is_file() for key in keys):
        for key in keys:
            shutil.copy2(cache / (key + ".tif"), inputs / ("v32_" + key + ".tif"))
    else:
        exported = WORK / tag / "source"
        exported.mkdir(parents=True, exist_ok=True)
        qupath(
            QUPATH,
            SOURCE / "export_reference.groovy",
            [BASE, tag, exported],
            exported / "export.log",
        )
        for key in keys:
            pixels = cv.imread(str(exported / (key + ".png")), 0)
            tf.imwrite(
                inputs / ("v32_" + key + ".tif"),
                (pixels > 0).astype("uint8"),
                metadata=None,
                compression="zlib",
            )
    data = Path("data") / str(entry["entryID"])
    (DEST / data).mkdir(exist_ok=True, parents=True)
    shutil.copy2(BASE / data / "thumbnail.jpg", DEST / data)


if __name__ == "__main__":
    import sys

    from approved_pdpn import approved, classify

    project = setup()
    for entry in project["images"]:
        tag = entry["imageName"]
        if len(sys.argv) > 1 and tag not in sys.argv[1:]:
            continue
        donor(entry)
        if len(sys.argv) > 1:
            out = WORK / tag
            out.mkdir(exist_ok=True, parents=True)
            inputs = DEST / "review/inputs" / tag
            classify(slide(entry), inputs, DEST / "review/method", out)
            _, _, stats = approved(inputs, out)
            print(tag, stats, flush=True)
