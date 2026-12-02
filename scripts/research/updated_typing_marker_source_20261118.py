#!/usr/bin/env python3
"""Replay existing accepted marker measurements with UUID joins and fixed levels.

No typing, thresholds, source files, state definitions or hypothesis models are
changed. ColIV retains continuous display values but has no cell-positive call.
"""
from pathlib import Path
import hashlib
import json
import os
os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
os.environ.setdefault('OMP_NUM_THREADS','1')
import numpy as np
import pandas as pd
import pyarrow.parquet as pq

ROOT=Path(__file__).resolve().parents[2]
OUT=ROOT/'output/h1_updated_typing_20261118/marker_source'
SOURCE_SELECTION=OUT.parent/'source_selection.json'
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2'
PACKAGE=ROOT/'output/component_build_20261102/initial_v20_source_package'
LEVELS=ROOT/'output/unclassified_candidate_review_20261103/source/levels.csv'
RAW=ROOT/'data/development/uniform-20donor-20261029-v19-qc-work/typing/redsea'
EDGE=ROOT/'output/app_hypotheses_20261104/shared/edge/cells'
RELEASE=ROOT/'tmp/duckdb-dev-release-20261103/artifacts/release-378843e/data'
MARKERS=['CD31','CD8a','CD3e','SMA','CD4','CD34','HLADR','PDPN','panCK','ECAD','CD163','SST','ColIV','VIM','CD20','LGALS3','B3TUBB','GCG','KRT14','GAP43','CD35','CHGA','PGP9.5','INS','CD44','CD45','NaKATPase','BCatenin','CD68','BActin','CK19']
POSITIVITY=[m for m in MARKERS if m!='ColIV']
HORMONES={'INS','GCG','SST','CHGA'}
IMMUNE_MARKERS=['CD45','CD3e','CD8a','CD4','CD20','CD68','CD163','HLADR','CD35','LGALS3','CD44','VIM']


def sha(path):
    return hashlib.file_digest(Path(path).open('rb'),'sha256').hexdigest()


def write_json(path,data):
    path.write_text(json.dumps(data,indent=2)+'\n')


def legacy_map(label):
    if 'Macrophage_LGALS3+' in label:return 'Macrophage_LGALS3+'
    if 'Macrophage_LGALS3-' in label:return 'Macrophage_LGALS3-'
    return label


def main():
    selection=json.loads(SOURCE_SELECTION.read_text())
    assert selection['authorized_for_analysis'] and Path(selection['app_root']).resolve()==APP.resolve()
    assert not selection['unreviewed_v22_used']
    u=json.loads((APP/'uniform_release.json').read_text())
    component=json.loads((APP/'component_selection.json').read_text())
    package=json.loads((PACKAGE/'initial_source_package.json').read_text())
    assert sha(APP/'uniform_release.json')==selection['uniform_release_sha256']
    assert sha(RELEASE/'manifest.json')==selection['production_manifest_sha256']
    assert sha(LEVELS)==u['levels_sha256']==component['files']['candidate/levels.csv']['sha256']
    shown_path=PACKAGE/'typing/display_levels.csv'
    initial_path=PACKAGE/'typing/levels.csv'
    null_path=PACKAGE/'typing/empty_area_nulls.csv'
    assert sha(shown_path)==component['files']['candidate/display_levels.csv']['sha256']
    assert sha(initial_path)==component['files']['nonendocrine/levels.csv']['sha256']
    for p in [shown_path,initial_path,null_path]:
        key=str(p.relative_to(PACKAGE));assert sha(p)==package['copied'][key]['sha256'],p
    lv=pd.read_csv(LEVELS).set_index(['image','marker']).sort_index()
    initial=pd.read_csv(initial_path).set_index(['image','marker']).sort_index()
    nonhormone=lv.index.get_level_values('marker').isin(HORMONES)==False
    pd.testing.assert_frame_equal(lv.loc[nonhormone],initial.reindex(lv.loc[nonhormone].index),check_exact=True)
    shown=pd.read_csv(shown_path).set_index(['image','marker'])
    nulls=pd.read_csv(null_path).set_index(['image','marker'])
    cohort=pd.read_csv(ROOT/'scripts/uniform/cohort.csv',dtype=str)
    assert len(cohort)==20 and not cohort.case_id.map(int).eq(78).any()
    (OUT/'by_case').mkdir(parents=True,exist_ok=True)
    plan={'selection_sha256':sha(SOURCE_SELECTION),'canonical_root':str(APP),'source_is_current_accepted_production':True,
        'unreviewed_v22_used':False,'existing_comparison':'log1p(clip(value,0,None)) > existing per-image level_log; source export missing-to-zero binary semantics preserved, measured flags supplied separately',
        'profiles':'Accepted per-image (raw-level)/(eligible-source-cell p99.9-level), clipped0–1, with original max fallback if top<=level; no new calibration',
        'ColIV':'Continuous display scale from existing empty-area null; no positive cell call, structural-only',
        'joins':'Persistent object_id only; independent served CSV profile check uses verified unique XY+phenotype key, never row order',
        'markers':MARKERS,'immune_associated_markers':IMMUNE_MARKERS,'input_hashes':{str(p):sha(p) for p in [SOURCE_SELECTION,APP/'uniform_release.json',APP/'component_selection.json',LEVELS,shown_path,initial_path,null_path]}}
    write_json(OUT/'protocol.json',plan)
    audits=[];aggregates=[];level_rows=[]
    for row in cohort.itertuples(index=False):
        case=str(int(row.case_id));image=row.image_name
        cp=APP/'cell_types'/f'{case}.parquet'
        ip=PACKAGE/'typing/identity'/f'{image}.parquet'
        rp=RAW/f'{image}.parquet'
        ep=EDGE/f'{case}.parquet'
        expected_raw=next(v for k,v in u['endocrine_object_audit']['input_sha256'].items() if k.endswith(f'/redsea/{image}.parquet'))
        assert sha(rp)==expected_raw,(image,'REDSEA binding')
        assert sha(ip)==package['copied'][str(ip.relative_to(PACKAGE))]['sha256']
        canonical=pd.read_parquet(cp)
        assert canonical.object_id.is_unique and not canonical.object_id.isna().any()
        identity_cols=['object_id','Ki67_pos']+[c for c in pq.read_schema(ip).names if c.startswith('pos__')]
        ident=pd.read_parquet(ip,columns=identity_cols).set_index('object_id')
        assert ident.index.is_unique and set(canonical.object_id)==set(ident.index)
        measurements={m:str(lv.loc[(image,m),'measurement']) if (image,m) in lv.index else str(shown.loc[(image,m),'measurement']) if (image,m) in shown.index else 'whole_cell' for m in MARKERS}
        columns={m:{'whole_cell':'Cell','nucleus':'Nucleus','membrane':'Membrane'}[measurements[m]]+'__'+m for m in MARKERS}
        needed=['object_id','qc_analysis_eligible','Nucleus__Ki67']+list(columns.values())
        raw=pd.read_parquet(rp,columns=list(dict.fromkeys(needed)))
        assert raw.object_id.is_unique
        eligible=raw.loc[raw.qc_analysis_eligible].set_index('object_id')
        assert set(canonical.object_id)==set(eligible.index),(image,'source eligibility')
        selected=eligible.reindex(canonical.object_id)
        values=selected[list(columns.values())].clip(lower=0).to_numpy(float)
        reference=eligible[list(columns.values())].clip(lower=0).to_numpy(float)
        logs=[]
        for m in MARKERS:
            if (image,m) in lv.index:
                value=float(lv.loc[(image,m),'level_log']);basis='accepted_typing_level'
            elif (image,m) in shown.index:
                value=float(shown.loc[(image,m),'level_log']);basis='accepted_display_level'
            else:
                assert m=='ColIV'
                value=float(np.log1p(nulls.loc[(image,m),'null_p99']));basis='accepted_empty_area_null_p99_display_only'
            logs.append(value)
            level_rows.append({'case_id':case,'image':image,'marker':m,'measurement':measurements[m],'level_log':value,'level_raw':float(np.expm1(value)),'basis':basis})
        levels_raw=np.expm1(logs)
        tops=np.nanpercentile(reference,99.9,axis=0)
        tops=np.where(tops>levels_raw,tops,np.nanmax(reference,axis=0))
        with np.errstate(divide='ignore',invalid='ignore'):
            scaled=np.clip((values-levels_raw)/np.where(tops>levels_raw,tops-levels_raw,np.inf),0,1)
            positive=np.isfinite(values)&(np.log1p(values)>np.asarray(logs))
        result=canonical[['object_id','case_id','phenotype','cell_region','islet_name','x_um','y_um','Ki67_pos']].copy()
        result['case_id']=case
        result=result.rename(columns={'phenotype':'phenotype_source'})
        result['phenotype']=result.phenotype_source.map(legacy_map)
        edge=pd.read_parquet(ep,columns=['object_id','edge_analysis_eligible']).set_index('object_id')
        assert edge.index.is_unique and result.object_id.isin(edge.index).all()
        result['edge_analysis_eligible']=edge.reindex(result.object_id).edge_analysis_eligible.to_numpy(bool)
        # Nuclear state is re-read on the selected source's existing threshold.
        ki67=selected['Nucleus__Ki67'].to_numpy(float)
        state=u['cell_states']['flags']['Ki67_pos']['by_image'][image]
        assert state['measurement']=='nucleus'
        assert float(lv.loc[(image,'Ki67'),'level_log'])==state['level_log']
        kipos=(np.log1p(np.clip(np.nan_to_num(ki67,nan=0.),0,None))>state['level_log']).astype('int8')
        np.testing.assert_array_equal(kipos,result.Ki67_pos.to_numpy())
        np.testing.assert_array_equal(kipos,ident.reindex(result.object_id).Ki67_pos.to_numpy())
        result['measured__Ki67']=np.isfinite(ki67)
        result['raw__Ki67']=ki67.astype('float32')
        for j,m in enumerate(MARKERS):
            result['measured__'+m]=np.isfinite(values[:,j])
            result['scaled__'+m]=scaled[:,j].astype('float32')
            if m=='ColIV':result['pos__'+m]=pd.array([pd.NA]*len(result),dtype='Int8')
            else:
                result['pos__'+m]=positive[:,j].astype('int8')
                if m not in HORMONES and 'pos__'+m in ident:
                    np.testing.assert_array_equal(result['pos__'+m],ident.reindex(result.object_id)['pos__'+m].to_numpy(),err_msg=image+'/'+m)
        assert result[[f'pos__{m}' for m in POSITIVITY]].isin([0,1]).all().all()
        result.to_parquet(OUT/'by_case'/f'{case}.parquet',index=False)
        print(f'{case}: {len(result)} UUID-linked accepted marker/state records written',flush=True)
        # Independent source-profile parity on a deterministic served object.
        drill=sorted((APP/'cells').glob(f'{case}_*.csv'))[0]
        sample=pd.read_csv(drill)
        keys=['x_um','y_um','phenotype_source']
        right=result[keys+[f'scaled__{m}' for m in MARKERS]]
        assert not right.duplicated(keys).any(),image
        left=sample.rename(columns={'X_centroid':'x_um','Y_centroid':'y_um','phenotype':'phenotype_source'})
        check=left.merge(right,on=keys,how='left',validate='many_to_one',indicator=True)
        assert check._merge.eq('both').all(),image
        error=0.
        for m in MARKERS:
            np.testing.assert_allclose(check[m],check['scaled__'+m],atol=1e-7,rtol=1e-6,equal_nan=True,err_msg=image+'/'+m)
            finite=np.isfinite(check[m])&np.isfinite(check['scaled__'+m])
            if finite.any():error=max(error,float(abs(check.loc[finite,m]-check.loc[finite,'scaled__'+m]).max()))
        cols=[f'pos__{m}' for m in POSITIVITY]+['Ki67_pos']
        g=result.groupby(['case_id','phenotype_source','cell_region'],dropna=False,sort=True)[cols].sum().reset_index()
        g['n_cells']=result.groupby(['case_id','phenotype_source','cell_region'],dropna=False,sort=True).size().to_numpy()
        aggregates.append(g)
        audits.append({'case_id':case,'image':image,'canonical_rows':len(result),'Ki67_pos_sum':int(kipos.sum()),'all_current_UUIDs_covered':True,
            'Ki67_exact_current_canonical_parity':True,'initial_nonhormone_identity_flag_parity':True,'profile_sample':str(drill),'sample_cells':len(check),'maximum_profile_scale_error':error,
            'raw_missing_by_marker':{m:int((~result['measured__'+m]).sum()) for m in MARKERS+['Ki67']},
            'input_hashes':{str(p):sha(p) for p in [cp,ip,rp,ep,drill]},'output_sha256':sha(OUT/'by_case'/f'{case}.parquet')})
    canonical_groups=pd.concat(aggregates,ignore_index=True)
    pd.DataFrame(level_rows).to_csv(OUT/'accepted_marker_levels.csv',index=False)
    canonical_groups.to_csv(OUT/'canonical_marker_group_sums.csv',index=False)
    # Independent anonymous-table validation aggregates directly by its own keys;
    # it is never joined to cells or assumed to preserve canonical row order.
    served=pq.read_table(RELEASE/'spatial/cell_distance.parquet',columns=['case_id','phenotype','cell_region','Ki67_pos']+[m+'_pos' for m in POSITIVITY]).to_pandas()
    served['case_id']=served.case_id.astype(str).str.replace(r'\.0$','',regex=True)
    served=served.rename(columns={'phenotype':'phenotype_source',**{m+'_pos':'pos__'+m for m in POSITIVITY}})
    keys=['case_id','phenotype_source','cell_region'];cols=[f'pos__{m}' for m in POSITIVITY]+['Ki67_pos']
    target=served.groupby(keys,dropna=False,sort=True)[cols].sum()
    target['n_cells']=served.groupby(keys,dropna=False,sort=True).size()
    observed=canonical_groups.set_index(keys).sort_index()[cols+['n_cells']]
    pd.testing.assert_frame_equal(observed,target[cols+['n_cells']],check_dtype=False,check_exact=True)
    manifest={**plan,'status':'passed','donors':len(audits),'canonical_rows':sum(a['canonical_rows'] for a in audits),'Ki67_positive_cells':sum(a['Ki67_pos_sum'] for a in audits),
        'direct_served_group_validation':'All 30 accepted marker-positive flags and Ki67 group sums and cell counts match exactly by case×original phenotype×region; no row-order join',
        'profiles_validated_all31_in_20_deterministic_object_samples':True,'by_image':audits,'script_sha256':sha(Path(__file__))}
    write_json(OUT/'manifest.json',manifest)
    print(json.dumps({k:manifest[k] for k in ['status','donors','canonical_rows','Ki67_positive_cells']},indent=2))


if __name__=='__main__':main()
