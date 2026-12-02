#!/usr/bin/env python3
"""Link the production binary marker states to UUIDs and object-associated core/peri cells."""
import hashlib
import json
from pathlib import Path

import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
OUT=ROOT/'output/app_hypotheses_20261104/h1_h4/data'
FIELDS=['LGALS3_pos','ECAD_pos','panCK_pos','CK19_pos']


def main():
    cols=['case_id','phenotype','cell_region','Ki67_pos',*FIELDS]
    fragments={}
    for chunk in pd.read_csv(APP/'cell_distance.csv',usecols=cols,chunksize=200000):
        for case,part in chunk.groupby('case_id',sort=False):fragments.setdefault(case,[]).append(part)
    objects=pd.read_csv(APP/'islet_spatial_lookup.csv'); paired=set(pd.read_csv(APP/'barlow_islet_features.csv',usecols=['islet_id']).islet_id); objects=objects[objects.combined_islet_id.isin(paired)]
    members=[]; checks=[]
    receipt=ROOT/'output/component_candidate_build_20261102_v2/cell_state_exports/summary.json'
    assert 'Within each donor, cell_types UUID order' in json.loads(receipt.read_text())['distance_row_contract']
    for case, parts in fragments.items():
        cells=pd.read_parquet(APP/'cell_types'/f'{case}.parquet').reset_index(drop=True)
        states=pd.concat(parts,ignore_index=True)
        if len(cells)!=len(states) or not cells.object_id.is_unique:
            raise ValueError(f'Cell inventory differs for {case}')
        for key in ['phenotype','cell_region','Ki67_pos']:
            if not (cells[key].to_numpy()==states[key].to_numpy()).all():raise ValueError(f'{case} row contract: {key}')
        if not states[FIELDS].isin([0,1]).all().all():raise ValueError('nonbinary marker state')
        cells[FIELDS]=states[FIELDS]
        source=cells[['object_id','x_um','y_um','phenotype',*FIELDS]]
        xy=['x_um','y_um','phenotype']
        for k in xy[:2]:source=source.assign(**{k:source[k].round(5)})
        if source.duplicated(xy).any():raise ValueError(f'{case}: nonunique coordinate-plus-phenotype keys require UUID resolution')
        merge_key=xy
        out_rows=0
        indexed=source.set_index(merge_key,verify_integrity=True)
        for key in objects.loc[objects.case_id.eq(case),'combined_islet_id']:
            d=pd.read_csv(APP/'cells'/f'{key}.csv',usecols=['X_centroid','Y_centroid','phenotype','cell_region']).rename(columns={'X_centroid':'x_um','Y_centroid':'y_um'})
            for k in xy[:2]:d[k]=d[k].round(5)
            match=d.join(indexed,on=merge_key,how='left',validate='one_to_one')
            if match.object_id.isna().any():raise ValueError(f'Unmatched {key} UUIDs')
            match['case_id']=case;match['islet_id']=key
            members.append(match[['case_id','islet_id','object_id','phenotype','cell_region',*FIELDS]])
            out_rows+=len(match)
        checks.append(dict(case_id=int(case),cells=len(cells),object_memberships=out_rows,duplicate_coordinates=int(source.duplicated(xy,keep=False).sum()),
                           region_label_ki67_exact=True,binary_fields=FIELDS))
        print(case,out_rows,flush=True)
    frame=pd.concat(members,ignore_index=True);assert not frame.duplicated(['islet_id','object_id']).any()
    frame.to_parquet(OUT/'binary_source_memberships.parquet',index=False)
    (OUT/'binary_source_binding.json').write_text(json.dumps({'release_gate':str(receipt.relative_to(ROOT)), 'gate_sha256':hashlib.sha256(receipt.read_bytes()).hexdigest(),'cell_distance_sha256':hashlib.sha256((APP/'cell_distance.csv').read_bytes()).hexdigest(),'per_donor':checks},indent=2)+'\n')

if __name__=='__main__':main()
