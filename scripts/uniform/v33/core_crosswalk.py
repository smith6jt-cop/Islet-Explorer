"""Name reviewed endocrine objects by their complete, calibrated outlines.

Input is the TSV from export_reviewed_cores.groovy. The previous edge audit is
matched by image and QuPath UUID. Its TIFF-rectangle decisions are historical
observations for review, separate from the final acquisition-coverage decision.
"""
import argparse
import csv
from collections import defaultdict
from decimal import Decimal
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import UUID

PREFIX = {"Islet": "Islet", "EndocrineCluster": "Cluster", "EndocrineSingle": "Single"}
AREA_THRESHOLD_UM2 = Decimal("962")


def build_crosswalk(rows, previous):
    audit = {}
    for item in previous:
        key = (item["image"], str(UUID(item["object_id"])))
        if key in audit:
            raise ValueError(f"Duplicate prior edge record {key}")
        audit[key] = item
    reserved = defaultdict(int)
    names, objects = set(), set()
    output = []
    for row in rows:
        image, uid = row["image"], str(UUID(row["object_id"]))
        old_class, old_name = row["old_class"], row["old_name"]
        prefix, sep, suffix = old_name.rpartition("_")
        if not sep or PREFIX.get(old_class) != prefix or not suffix.isdecimal():
            raise ValueError(f"Unexpected {old_class} name {old_name} in {image}")
        if (image, old_name) in names or (image, uid) in objects:
            raise ValueError(f"Duplicate reviewed name or UUID in {image}: {old_name}, {uid}")
        names.add((image, old_name))
        objects.add((image, uid))
        reserved[image, old_class] = max(reserved[image, old_class], int(suffix))
        area = Decimal(row["core_area_um2"])
        if not area.is_finite() or area <= 0:
            raise ValueError(f"Invalid calibrated area for {image} {uid}")
        new_class = old_class
        if old_class != "EndocrineSingle":
            new_class = "Islet" if area >= AREA_THRESHOLD_UM2 else "EndocrineCluster"
        prior = audit.get((image, uid), {})
        output.append(dict(image=image, object_id=uid, old_class=old_class, old_name=old_name,
                           core_area_um2=str(area), new_class=new_class, new_name=old_name,
                           prior_audit_match=bool(prior), prior_object_name=prior.get("object_name", ""),
                           prior_core_complete=prior.get("core_complete", ""),
                           prior_exclusion_reason=prior.get("exclusion_reason", "")))
    output.sort(key=lambda row: (row["image"], row["object_id"]))
    for row in output:
        if row["new_class"] != row["old_class"]:
            key = (row["image"], row["new_class"])
            reserved[key] += 1
            row["new_name"] = f"{PREFIX[row['new_class']]}_{reserved[key]}"
    unmatched = [audit[key] for key in sorted(audit.keys() - objects)]
    return output, unmatched


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reviewed_cores", type=Path)
    parser.add_argument("prior_edge_audit", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    with args.reviewed_cores.open() as cores, args.prior_edge_audit.open() as previous:
        prior = csv.DictReader(previous)
        rows, unmatched = build_crosswalk(csv.DictReader(cores, delimiter="\t"), prior)
        prior_fields = prior.fieldnames
    if not rows or not prior_fields:
        raise ValueError("Empty object inventory or missing prior audit header")
    target = args.output_dir
    if target.exists():
        parser.error(f"Output already exists: {target}")
    target.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=target.parent) as staging:
        result = Path(staging) / "result"
        result.mkdir()
        for name, fields, records in [
            ("core_crosswalk.csv", list(rows[0]), rows),
            ("unmatched_prior_objects.csv", prior_fields, unmatched),
        ]:
            with (result / name).open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=fields)
                writer.writeheader()
                writer.writerows(records)
        result.rename(target)


if __name__ == "__main__":
    main()
