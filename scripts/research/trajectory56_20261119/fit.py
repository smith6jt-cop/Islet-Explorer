"""Run the released 56-feature engine and save the ordering for held-out tests."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
root = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(root/'app/shiny_app/python'))
import paga_pseudotime as engine
out = root/'output/trajectory56_20261119'
engine._FEATURES_CSV = str(out/'barlow_islet_features.csv')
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
