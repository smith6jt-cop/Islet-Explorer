"""Reopen saved QuPath hierarchies and compare their native polygon rasters with review receipts."""

import argparse
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from tempfile import TemporaryDirectory

from PIL import Image

from approved_pdpn import qupath


def verify_entry(project, qupath_executable, entry):
    tag = entry["imageName"]
    review = json.loads((project / "review" / f"{tag}.json").read_text())
    layers = review["layers"]
    if set(layers) != {"pdpn", "cd31", "cd34", "nerve", "collagen"}:
        raise ValueError(f"{tag}: incomplete structure inventory")
    hashes = {}
    with TemporaryDirectory(prefix="v33-readback-") as temporary:
        work = Path(temporary)
        log = work / "qupath.log"
        try:
            qupath(qupath_executable, Path(__file__).with_name("export_reference.groovy"),
                   [project, tag, work], log)
            for name, expected in layers.items():
                with Image.open(work / f"{name}.png") as raster:
                    if raster.mode != "L" or raster.size[::-1] != tuple(review["native_shape"]):
                        raise ValueError(f"{tag}/{name}: unexpected raster dimensions or type")
                    digest = hashlib.sha256(raster.tobytes()).hexdigest()
                if digest != expected["sha256"]:
                    raise ValueError(f"{tag}/{name}: saved pixels differ from the review receipt")
                hashes[name] = digest
        except Exception:
            if log.exists():
                print(log.read_text()[-3000:], flush=True)
            raise
    print(f"{tag}: {len(hashes)} saved masks matched", flush=True)
    return tag, hashes


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("project", type=Path, help="directory containing project.qpproj")
    ap.add_argument("receipt", type=Path, help="new JSON file for the verification results")
    ap.add_argument("--qupath", default="QuPath")
    ap.add_argument("--workers", type=int, default=1)
    args = ap.parse_args()
    project = args.project.resolve()
    entries = json.loads((project / "project.qpproj").read_text())["images"]
    if len(entries) != 20 or len({e["imageName"] for e in entries}) != 20:
        raise ValueError("Expected the 20 distinct approved donors")

    def verify(entry):
        return verify_entry(project, args.qupath, entry)

    with ThreadPoolExecutor(args.workers) as pool:
        results = dict(pool.map(verify, entries))
    with args.receipt.open("x") as stream:
        json.dump(results, stream, sort_keys=True, indent=2)
        stream.write("\n")


if __name__ == "__main__":
    main()
