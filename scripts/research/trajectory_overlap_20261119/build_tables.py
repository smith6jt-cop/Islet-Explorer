"""Build a versioned release of the three cell-table families and object summaries."""
from pathlib import Path
from tempfile import TemporaryDirectory
import hashlib
import json
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import pyarrow as pa

root = Path(__file__).resolve().parents[3]
out = root / 'output/trajectory_overlap_20261119'
base = root/'data/development/uniform-20donor-20261102-component-app-v2'
archive = root/'output/v19_v20_component_comparison_20261102/endocrine/authoritative_run/typing/context'
dest = root/'data/development/component-v2-cell-overlap-20261119'
cols = ['crossed_frac_nerve','crossed_frac_lymphatic','crossed_frac_vessel']
cell_key = ['X_centroid','Y_centroid','phenotype','Ki67_pos']
manifest = json.loads((base/'component_selection.json').read_text())
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def append_csv(source, target, reference, donor_table):
    frame = pd.read_csv(source, float_precision='round_trip',keep_default_na=False)
    key = pd.MultiIndex.from_frame(frame[cell_key])
    positions = reference.index.get_indexer(key)
    if min(positions)<0 or len(np.unique(positions))!=len(positions):
        raise ValueError(f'Unmatched or repeated cell in {source}')
    if donor_table and len(frame)!=len(reference):
        raise ValueError(f'Incomplete donor table {source}')
    hit = reference.iloc[positions]
    if not np.array_equal(frame.cell_region,hit.cell_region):
        raise ValueError(f'Region mismatch in {source}')
    if donor_table and not np.array_equal(frame.islet_name,hit.islet_name.fillna('')):
        raise ValueError(f'Owner mismatch in {source}')
    vals = hit[cols].to_numpy()
    # Keep every original field byte-for-byte, including reported marker precision.
    with source.open('rb') as src, target.open('wb') as dst:
        dst.write(src.readline().rstrip(b'\r\n')+b','+','.join(cols).encode()+b'\n')
        for line, row in zip(src,vals,strict=True):
            dst.write(line.rstrip(b'\r\n')+b','+','.join(map(str,row)).encode()+b'\n')
    return pd.DataFrame(vals,columns=cols).groupby(frame.cell_region).agg(['mean','size'])

with TemporaryDirectory(dir=dest.parent) as temp:
    stage=Path(temp)/'tables'
    for name in ['cells','donors','cell_types']:
        (stage/name).mkdir(parents=True)
    summaries=[]
    receipts=[]
    for tag, info in manifest['images'].items():
        cid=str(int(tag.split('_')[-1]))
        fname=tag+'.parquet'
        path=archive/fname
        wanted=info['inputs']['structure_source/context/'+fname]['sha256']
        assert digest(path)==wanted
        context=pd.read_parquet(path,columns=['object_id']+cols).set_index('object_id',verify_integrity=True)
        old=base/'cell_types'/(cid+'.parquet')
        table=pq.read_table(old)
        cells=table.to_pandas()
        assert cells.object_id.is_unique
        matched=context.loc[cells.object_id,cols].reset_index(drop=True)
        assert np.isfinite(matched).all().all() and matched.ge(0).all().all() and matched.le(1).all().all()
        for c in cols:
            table=table.append_column(c,pa.array(matched[c]))
        new=stage/'cell_types'/old.name
        pq.write_table(table,new,compression='zstd')
        assert pq.read_table(new).equals(table)
        ref=pd.concat([cells,matched],axis=1).rename(columns={'x_um':'X_centroid','y_um':'Y_centroid'})
        ref=ref.set_index(cell_key,verify_integrity=True)
        append_csv(base/'donors'/(cid+'.csv'),stage/'donors'/(cid+'.csv'),ref,True)
        files=sorted((base/'cells').glob(cid+'_*.csv'))
        for f in files:
            agg=append_csv(f,stage/'cells'/f.name,ref,False)
            row={'islet_id':f.stem}
            for region in ('core','peri'):
                row['n_'+region]=int(agg.loc[region,(cols[0],'size')])
                for col in cols:
                    row[region+'_'+col]=agg.loc[region,(col,'mean')]
            summaries.append(row)
        receipts.append(dict(case_id=cid,cells=len(cells),objects=len(files),context_sha256=wanted,parent_sha256=digest(old),enriched_sha256=digest(new)))
    assert len(receipts)==20 and sum(r['cells'] for r in receipts)==3199606 and len(summaries)==4848
    pd.DataFrame(receipts).to_csv(stage/'release_manifest.csv',index=False)
    pd.DataFrame(summaries).to_csv(stage/'object_overlap.csv',index=False)
    if dest.exists(): raise FileExistsError(dest)
    stage.rename(dest)
