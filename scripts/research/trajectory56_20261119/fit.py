"""Run the released 56-feature engine and save the ordering for held-out tests."""
from pathlib import Path
import hashlib
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import json
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parents[3]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--engine", type=Path, required=True,
                    help="Archived paga_pseudotime.py from revision 8afcbd3")
parser.add_argument("--output", type=Path)
parser.add_argument("--features", type=Path)
args = parser.parse_args()
if hashlib.sha256(args.engine.read_bytes()).hexdigest() != "49f7d00ed1c0891d581995c009b817f34fa71203ce071fd647c70b0775990148":
    parser.error("The supplied engine differs from the historical fit at 8afcbd3")
spec = spec_from_file_location("paga_pseudotime", args.engine)
engine = module_from_spec(spec)
spec.loader.exec_module(engine)
out = args.output or root/'output/trajectory56_20261119'
out.mkdir(exist_ok=True, parents=True)
engine._FEATURES_CSV = str(args.features or out/'barlow_islet_features.csv')
if not Path(engine._FEATURES_CSV).is_file():
    parser.error(f"Missing historical feature table: {engine._FEATURES_CSV}")
r = engine.compute_pseudotime(10)
ctx = engine._context(10,None)
frame = ctx['sub']
coords = frame[['islet_id','total_cells_peri']].copy()
coords['pseudotime_oriented'] = r['pseudotime']
assert len(coords)==1398 and np.isfinite(coords.pseudotime_oriented).all() and len(r['features'])==56
coords.to_csv(out/'diffusion_coordinates.csv',index=False)
science = dict(n_objects=len(frame), features=r['features'], policy=r['input_policy'],
               root=r["root_islet_id"], root_donor=r["root_donor"], root_method=r["root_method"], finite=True,
               n_without_inputs=r['n_without_inputs'])
(out/'provenance.json').write_text(json.dumps(science,indent=2))
