"""Run cohort stages with per-donor logs. All outputs belong to the v33 project."""

import argparse
import subprocess
from concurrent.futures import ThreadPoolExecutor

from approved_pdpn import classify, qupath, read
from prepare_review import (
    BASE,
    DEST,
    PYTHON,
    QUPATH,
    SOURCE,
    WORK,
    acquisition_rows,
    donor,
    slide,
)


def run(stage, entry):
    tag = entry["imageName"]
    out = WORK / tag
    out.mkdir(parents=True, exist_ok=True)
    inputs, method = DEST / "review/inputs" / tag, DEST / "review/method"
    if stage == "classify":
        donor(entry)
        classify(slide(entry), inputs, method, out)
    elif stage == "objects":
        from create_v33 import create

        create(slide(entry), inputs, method, out)
    elif stage in ("save", "update"):
        qupath(
            QUPATH,
            SOURCE / "save_verify.groovy",
            [tag, DEST, DEST, out, "update"]
            if stage == "update"
            else [tag, BASE, DEST, out, "physical"]
            if tag in acquisition_rows()
            else [tag, BASE, DEST, out],
            out / "save.log",
        )
    print(stage, tag, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("stage", choices=["classify", "objects", "save", "update"])
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--donors", nargs="+")
    parser.add_argument("--except-donor", nargs="+", default=[])
    a = parser.parse_args()
    rows = [
        e
        for e in read(DEST / "project.qpproj")["images"]
        if (not a.donors or e["imageName"] in a.donors)
        and e["imageName"] not in a.except_donor
    ]
    # Use independent processes for native mask calculations to release their heaps.
    if a.stage == "objects" and len(rows) > 1:

        def job(e):
            path = WORK / e["imageName"] / "objects.log"
            with path.open("w") as log:
                subprocess.run(
                    [PYTHON, __file__, "objects", "--donors", e["imageName"]],
                    stdout=log,
                    stderr=subprocess.STDOUT,
                    check=True,
                )
    else:

        def job(e):
            run(a.stage, e)

    with ThreadPoolExecutor(a.workers) as pool:
        list(pool.map(job, rows))
