"""Rebuild reference geometry from the verified acquisition when the archived classifier used HLADR."""

import hashlib
import sys
import tempfile
import shutil
from xml.etree import ElementTree
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from shapely.geometry import shape

from approved_pdpn import geometry_id, paint_archived, qupath, read, write
from prepare_review import ARCHIVE, ARCHIVE_ROOT, DEV, QUPATH, SOURCE

sys.path.insert(0, str(SOURCE.parent / "typing"))
import levels
import registry
from redsea_cells import Channels, despeckle


def corrected_ome(row, directory):
    """Make a private copy before changing OME names. Keep all original image planes."""
    source = Path(row["v33_source"])
    path = directory / source.name
    with tifffile.TiffFile(source) as tif:
        original = tif.ome_metadata
    names = [
        c.get("Name") for c in ElementTree.fromstring(original).findall(".//{*}Channel")
    ]
    if names[8:10] != ["HLADR", "PDPN"] or any(
        original.count(f'Name="{m}"') != 1 for m in names[8:10]
    ):
        raise ValueError(f"{source}: unexpected historical OME channel order")
    xml = (
        original.replace('Name="HLADR"', 'Name="__SWAP__"')
        .replace('Name="PDPN"', 'Name="HLADR"')
        .replace('Name="__SWAP__"', 'Name="PDPN"')
    )
    if not path.is_file():
        directory.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=directory, delete=False) as stream:
            tmp = Path(stream.name)
        try:
            shutil.copyfile(source, tmp)
            tifffile.tiffcomment(tmp, xml)
            with tifffile.TiffFile(tmp) as tif:
                if tif.ome_metadata != xml:
                    raise ValueError("OME metadata update failed")
            tmp.replace(path)
        finally:
            tmp.unlink(missing_ok=True)
    with tifffile.TiffFile(path) as tif:
        if (
            tif.ome_metadata != xml
            or path.samefile(source)
            or path.stat().st_size != source.stat().st_size
        ):
            raise ValueError(f"{path}: invalid corrected OME")
    return path


def rebuild(row, inputs, method, work):
    tag = row["image"]
    cfg = read(inputs / "approved.json")
    receipt = read(ARCHIVE / "lymphatic_despeckle_gate_v1/records" / (tag + ".json"))
    original = Path(row["historical_quantification"]["path"])
    reader = Channels(str(original))
    try:
        native = reader.native(row["historical_quantification_PDPN_index"])
        clean = despeckle(native)
    finally:
        reader.close()
    cfg["historical_classifier_baseline"] = {
        "measured_antigen": "HLADR",
        "filtered_sha256": receipt["inputs"]["detection"]["pdpn_raw"]["sha256"],
        "geometry_source": receipt["inputs"]["source_objects"],
        "gated_geometry_source": receipt["output_path"],
        "gated_sha256": receipt["output_sha256"],
        "level": receipt["parameters"]["pdpn_level_raw"],
    }
    source_levels = Path(receipt["inputs"]["levels"]["path"])
    if (
        hashlib.sha256(source_levels.read_bytes()).hexdigest()
        != receipt["inputs"]["levels"]["sha256"]
    ):
        raise ValueError("Archived level input changed")
    recorded = pd.read_csv(source_levels).set_index(["image", "marker"])
    table = (ARCHIVE_ROOT / "data/development/uniform-20donor-20261027/typing/redsea") / (tag + ".parquet")
    frame = pd.read_parquet(
        table, columns=["qc_analysis_eligible", "Cell__HLADR", "Cell__PDPN"]
    )
    d = frame.loc[frame.qc_analysis_eligible].copy()
    reg = registry.load()
    for k in ("PDPN", "HLADR"):
        v = levels.level_for(
            d, reg, k, "whole_cell", "peak_dense", reg.const("POSITIVITY_K"), np.nan
        )
        old = recorded.loc[(tag, k)]
        if (
            old.method != "peak_dense"
            or old.measurement != "whole_cell"
            or not np.isclose(v["level_log"], old.level_log, rtol=0, atol=1e-12)
        ):
            raise ValueError(f"{tag}: archived calibration is inconsistent")
    d["Cell__PDPN"] = d["Cell__HLADR"]
    cfg["level"] = levels.level_for(
        d, reg, "PDPN", "whole_cell", "peak_dense", reg.const("POSITIVITY_K"), np.nan
    )["level_raw"]
    cfg["filtered_sha256"] = hashlib.sha256(clean.astype("<u2", copy=False)).hexdigest()
    cfg["baseline_kind"] = "physical_acquisition"
    cfg["corrected_pdpn_band"] = True
    cfg["physical_quantification_image"] = str(original)
    cfg["physical_quantification_plane"] = row["historical_quantification_PDPN_index"]
    checks = read(inputs / "channel_checks.json")
    for region in checks["regions"]:
        x, y, w, h = (region[n] for n in ("x", "y", "w", "h"))
        region["original_sum"] = int(native[y : y + h, x : x + w].sum())
        region["despeckled_sum"] = int(clean[y : y + h, x : x + w].sum())
    write(inputs / "channel_checks.json", checks)
    work.mkdir(exist_ok=True, parents=True)
    tifffile.imwrite(
        work / "filtered.ome.tif",
        clean,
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
        QUPATH,
        method / "classify.groovy",
        [work, method, inputs],
        work / "classifier.log",
    )
    features = read(work / "classified.geojson")["features"]
    # Draw in reference export order to reproduce the historical inclusive raster where polygons touch.
    tissue = np.zeros(clean.shape, "uint8")
    for f in read(inputs / "tissue.geojson")["features"]:
        if f["properties"]["classification"]["name"] == "Tissue":
            geom = f["geometry"]
            for ring in (
                geom["coordinates"]
                if geom["type"] == "MultiPolygon"
                else [geom["coordinates"]]
            ):
                paint_archived(tissue, ring, 1)
    labels = np.zeros(clean.shape, "int32")
    ids = []
    for i, f in enumerate(features, 1):
        g = f["geometry"]
        if g["type"] != "Polygon":
            raise ValueError("Unexpected reference geometry")
        ids.append(geometry_id(shape(g)))
        paint_archived(labels, g["coordinates"], i)
    if len(set(ids)) != len(ids):
        raise ValueError("Duplicate acquisition classifier geometry")
    fg = (labels > 0) & (tissue > 0)
    owners = labels[fg]
    sizes = np.bincount(owners, minlength=len(ids) + 1)[1:]
    sums = np.bincount(owners, weights=clean[fg], minlength=len(ids) + 1)[1:]
    keep = (sizes * 0.3774**2 >= 4) & (sums >= cfg["level"] * sizes)
    cfg["classified_geometry_ids"] = ids
    cfg["gated_geometry_ids"] = [k for k, yes in zip(ids, keep) if yes]
    write(inputs / "approved.json", cfg)

    checks = pd.read_parquet(
        DEV / "physical-marker-measurements/cells" / (tag + ".parquet"),
        columns=[
            "Cell: PDPN: Mean",
            "Cell: HLADR: Mean",
            "whole_fold__PDPN",
            "whole_fold__HLADR",
        ],
    )
    typed_ids = pd.read_parquet(
        DEV.parents[1] / "tmp/v24-replay/identity" / (tag + ".parquet"),
        columns=["object_id"],
    ).object_id
    checks.loc[
        ~checks.index.isin(typed_ids), ["whole_fold__PDPN", "whole_fold__HLADR"]
    ] = np.nan
    checks.sample(min(1000, len(checks)), random_state=5057).to_csv(
        inputs / "cell_checks.tsv", sep="\t", header=False
    )
