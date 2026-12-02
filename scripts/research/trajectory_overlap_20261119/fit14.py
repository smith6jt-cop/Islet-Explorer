"""Fit the released cohort through the app engine and verify every input against raw counts."""
from pathlib import Path
import hashlib
import json
import sys
import pandas as pd
import numpy as np
root=Path(__file__).resolve().parents[3]
sys.path.insert(0,str(root/'app/shiny_app/python'))
import paga_pseudotime as engine
out=root/'output/trajectory14_20261119'
out.mkdir(exist_ok=True)
path=root/'data/development/uniform-20donor-20261102-component-app-v2/barlow_islet_features.csv'
engine._FEATURES_CSV=str(path)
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
