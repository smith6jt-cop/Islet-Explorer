"""Recover PDPN and HLADR measurements on the original cell UUIDs and native acquisition scale."""

import argparse
import hashlib
import json
import tempfile
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import levels
import registry

MARKERS = ("PDPN", "HLADR")
ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "data/development/physical-marker-measurements"


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def read_cells(path, id_column, fields):
    tab = pd.read_parquet(path, columns=[id_column, *fields]).set_index(id_column)
    if tab.index.hasnans or not tab.index.is_unique:
        raise ValueError(f"Missing or duplicate cell UUID in {path}")
    tab.index.name = "object_id"
    return tab


def one(row, archive, raw_root, out, thresholds):
    tag = row["image"]
    raw_file = raw_root / "cells" / (tag + ".parquet")
    signal_file = archive / "redsea" / raw_file.name
    cov_file = archive / "coverage" / raw_file.name
    signal_rec = json.loads(signal_file.with_suffix(".json").read_text())
    cov_rec = json.loads(cov_file.with_suffix(".json").read_text())
    if (
        cov_rec["inputs"]["image"] != row["historical_quantification"]
        or cov_rec["inputs"]["channels"] != signal_rec["channels"]
        or sha(cov_file) != cov_rec["parquet_sha256"]
    ):
        raise ValueError(f"{tag}: unrecognized historical coverage source")
    stat = Path(signal_rec["image_path"]).stat()
    if (
        stat.st_size != row["historical_quantification"]["size"]
        or stat.st_mtime_ns != row["historical_quantification"]["mtime_ns"]
    ):
        raise ValueError(f"{tag}: source image changed")
    idx = row["historical_quantification_PDPN_index"]
    legacy = signal_rec["channels"][idx]
    if legacy != row["historical_PDPN_column"] or any(
        m in signal_rec["uncorrected_channels"] for m in MARKERS
    ):
        raise ValueError(f"{tag}: incompatible channel or compensation policy")
    partner = {"PDPN": legacy, "HLADR": next(m for m in MARKERS if m != legacy)}
    raw_fields = [
        f
        for f in pq.ParquetFile(raw_file).schema.names
        if any(f": {m}: " in f for m in MARKERS)
    ]
    if len(raw_fields) != 32:
        raise ValueError(
            f"{tag}: expected four compartment statistics in each of four compartments for each antigen"
        )
    compartments = ["Cell", "Cytoplasm", "Membrane", "Nucleus"]
    signal_fields = [f"{c}__{m}" for c in compartments for m in MARKERS]
    coverage_fields = [f"{c}__{m}" for c in ("cov", "covint") for m in MARKERS]
    raw = read_cells(raw_file, "Object ID", raw_fields)
    signal = read_cells(
        signal_file, "object_id", ["qc_analysis_eligible", *signal_fields]
    )
    cov = read_cells(cov_file, "object_id", ["n_interior_pixels", *coverage_fields])
    if any(
        len(signal) != len(x) or not signal.index.isin(x.index).all()
        for x in [raw, cov]
    ):
        raise ValueError(f"{tag}: source UUID sets differ")
    tab = pd.concat(
        [signal, raw.reindex(signal.index), cov.reindex(signal.index)], axis=1
    )
    rename = {}
    for m, physical in partner.items():
        rename.update(
            {
                k: k.replace(f": {physical}: ", f": {m}: ")
                for k in raw_fields
                if f": {physical}: " in k
            }
        )
        rename.update(
            {
                k: k.removesuffix(physical) + m
                for k in signal_fields + coverage_fields
                if k.endswith("__" + physical)
            }
        )
    tab = tab.rename(columns=rename)
    if tab.columns.has_duplicates:
        raise ValueError(f"{tag}: duplicate remapped measure")
    reg = registry.load()
    threshold_rows = []
    for m, physical_source in partner.items():
        old = thresholds.loc[(tag, physical_source)]
        if old.measurement != "whole_cell" or old.method != "peak_dense":
            raise ValueError(
                f"{tag}: coverage requires recalculation on a different method"
            )
        d = tab.loc[tab.qc_analysis_eligible]
        calibrated = levels.level_for(
            d, reg, m, "whole_cell", "peak_dense", reg.const("POSITIVITY_K"), np.nan
        )
        # Coverage can follow a physical plane only if its recomputed threshold selects exactly the
        # same native integer pixels. Reproduce the cell threshold independently as well.
        np.testing.assert_allclose(
            calibrated["level_log"], old.level_log, rtol=0, atol=1e-12
        )
        assert np.ceil(calibrated["level_raw"]) == np.ceil(old.level_raw)
        fold = np.log1p(tab["Cell__" + m].astype(float)) - calibrated["level_log"]
        tab["whole_fold__" + m] = fold
        tab["whole_positive__" + m] = fold.gt(0).where(fold.notna()).astype("boolean")
        threshold_rows.append(
            dict(
                image=tag,
                marker=m,
                historical_column=physical_source,
                level_raw=calibrated["level_raw"],
                level_log=calibrated["level_log"],
                calibrated_cells=len(d),
            )
        )
    path = out / "cells" / (tag + ".parquet")
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as handle:
        temporary = Path(handle.name)
    try:
        tab.to_parquet(temporary, compression="zstd")
        pd.testing.assert_frame_equal(pd.read_parquet(temporary), tab)
        temporary.replace(path)
    finally:
        temporary.unlink(missing_ok=True)
    return threshold_rows, dict(
        image=tag,
        rows=len(tab),
        raw_file=str(raw_file),
        raw_sha256=sha(raw_file),
        redsea_file=str(signal_file),
        redsea_sha256=sha(signal_file),
        coverage_file=str(cov_file),
        coverage_sha256=cov_rec["parquet_sha256"],
        output_sha256=sha(path),
        remapped=legacy != "PDPN",
    )


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--archive", type=Path, default=ROOT / "tmp/v24-replay")
    ap.add_argument(
        "--raw-root",
        type=Path,
        default=ROOT / "data/development/uniform-20donor-20261029-v19-qc-work",
    )
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--channel-audit", type=Path, default=OUT / "channel_audit.json")
    a = ap.parse_args()
    rows = json.loads(a.channel_audit.read_text())
    levels_file = a.archive / "levels.csv"
    thresholds = pd.read_csv(levels_file).set_index(["image", "marker"])
    if not thresholds.index.is_unique:
        raise ValueError("Duplicate donor and marker calibration")
    (a.out / "cells").mkdir(parents=True, exist_ok=True)

    def run(row):
        return one(row, a.archive, a.raw_root, a.out, thresholds)

    with ThreadPoolExecutor(4) as workers:
        results = list(workers.map(run, rows))
    pd.DataFrame([t for items, _ in results for t in items]).to_csv(
        a.out / "thresholds.csv", index=False
    )
    records = [r for _, r in results]
    manifest = dict(
        schema="acquisition_marker_measurements/1",
        levels_sha256=sha(levels_file),
        cells=sum(r["rows"] for r in records),
        corrected_cells=sum(r["rows"] for r in records if r["remapped"]),
        images=records,
    )
    (a.out / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print(manifest["cells"], manifest["corrected_cells"])


if __name__ == "__main__":
    main()
