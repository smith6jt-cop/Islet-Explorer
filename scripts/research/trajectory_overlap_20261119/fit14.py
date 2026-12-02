"""Fit the released cohort through the app engine and verify every input against raw counts."""
from pathlib import Path
import hashlib
import json
import argparse
from importlib.util import module_from_spec, spec_from_file_location
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[3]
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("--engine", type=Path, required=True,
                    help="Archived paga_pseudotime.py from revision d2752f6")
parser.add_argument("--output", type=Path)
parser.add_argument("--features", type=Path)
args = parser.parse_args()
if hashlib.sha256(args.engine.read_bytes()).hexdigest() != "8a15e4e74c897b6bfb93cba450894f5e8f04cb1351b6e26f54f8c9e5a4a5a78a":
    parser.error("The supplied engine differs from the historical fit at d2752f6")
spec = spec_from_file_location("paga_pseudotime", args.engine)
engine = module_from_spec(spec)
spec.loader.exec_module(engine)
out=args.output or root/'output/trajectory14_20261119'
out.mkdir(exist_ok=True, parents=True)
path=args.features or root/'data/development/uniform-20donor-20261102-component-app-v2/barlow_islet_features.csv'
engine._FEATURES_CSV=str(path)
if not Path(engine._FEATURES_CSV).is_file():
    parser.error(f"Missing historical feature table: {engine._FEATURES_CSV}")
result=engine.compute_pseudotime(10)
ctx=engine._context(10,None)
frame=ctx['sub']
names,matrix=engine.trajectory_inputs(frame)
assert (len(frame),len(names))==(1398,14)
for i,name in enumerate(names):
    region,label=name.split('_',1)
    regions=['core','peri'] if region=='combined' else [region]
    counts=[c for c in frame if c.startswith('n_') and any(c.startswith(f'n_{r}_') for r in regions)
            and engine.trajectory_class(c.split('_',2)[2])==label]
    expected=np.log1p(frame[counts].sum(axis=1)/frame.n_endocrine_core.clip(lower=1))
    np.testing.assert_allclose(matrix[:,i],expected,atol=1e-12)
pt=np.array(result['pseudotime'])
assert np.isfinite(pt).all()
coords=frame[['islet_id','total_cells_peri']].copy()
coords['pseudotime_oriented']=pt
coords.to_csv(out/'diffusion_coordinates.csv',index=False)
meta=dict(n_objects=len(pt),features=names,policy=result['input_policy'],root=frame.islet_id[ctx['inv']==ctx['root']].iloc[0],finite=True,n_without_inputs=result['n_without_inputs'])
(out/'provenance.json').write_text(json.dumps(meta,indent=2))
print(meta)
