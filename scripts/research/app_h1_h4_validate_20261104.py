#!/usr/bin/env python3
"""Verify the delivered November plots, measurements, model counts and source identities."""
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT=Path(__file__).resolve().parents[2]
APP=ROOT/'data/development/uniform-20donor-20261102-component-app-v2';RUN=ROOT/'output/app_hypotheses_20261104'; OUT=RUN/'h1_h4'
DATA=OUT/'data';STATS=OUT/'statistics'


def sha(path):
    with path.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    plots=pd.read_csv(OUT/'figure_manifest.csv').fillna('')
    welch_present=(STATS/'h1_welch_omnibus.csv').is_file()
    assert len(plots)==12+int(welch_present) and plots.stem.is_unique
    if welch_present:
        assert 'h1_welch_donor_slopes' in set(plots.stem)
        points=pd.read_csv(DATA/'h1_welch_plot_coordinates.csv')
        donors=points[points.kind.eq('donor')].set_index('case_id').sort_index()
        fits=pd.read_csv(STATS/'h1_primary_donor_coefficients.csv').set_index('case_id').sort_index()
        assert len(donors)==20 and donors.index.equals(fits.index) and np.allclose(donors.y,fits.standardized_beta)
        assert len(points)==26
    primary=pd.read_csv(OUT/'primary_comparisons.csv');assert len(primary)==4 and primary.hypothesis.is_unique
    inputs={};source_paths=[APP/'uniform_release.json',APP/'islet_explorer.h5ad',APP/'collagen_iv_provenance.json',APP/'cell_distance.csv',APP/'barlow_islet_features.csv',APP/'islet_spatial_lookup.csv',RUN/'shared/objects.parquet',RUN/'shared/edge/edge_manifest.json']
    for p in sorted((APP/'gson').glob('*.gz')):source_paths.append(p)
    for p in sorted((APP/'cell_types').glob('*.parquet')):source_paths.append(p)
    for p in source_paths:inputs[str(p.relative_to(ROOT))]=sha(p)
    for p in sorted((OUT/'geometry').glob('*_binding.json')):
        q=json.loads(p.read_text());assert q['geometry_sha256']==inputs[q['geometry_file']]
    objects=pd.read_parquet(RUN/'shared/objects.parquet');objects['case_id']=objects.case_id.astype(int)
    selection={};cohorts=[]
    for h in primary.hypothesis:
        d=pd.read_parquet(DATA/f'{h.lower()}_analysis_objects.parquet')
        if h=='H3':d=d[d.width_um.eq(10)]
        if h=='H4':d=d[d.variant.eq('primary')]
        assert d.islet_id.is_unique and len(d)==primary.loc[primary.hypothesis.eq(h),'n_objects'].iloc[0] and d.case_id.nunique()==20
        v=d[['islet_id','case_id','n_beta_core','n_immune_core','n_immune_peri']].merge(objects[['islet_id','case_id','n_beta_core','n_immune_core','n_immune_peri']],on=['islet_id','case_id'],validate='one_to_one')
        for col in ['n_beta_core','n_immune_core','n_immune_peri']:assert (v[col+'_x']==v[col+'_y']).all()
        for disease,q in d.groupby('donor_status'):cohorts.append({'hypothesis':h,'donor_status':disease,'objects':len(q),'donors':q.case_id.nunique(),'embedded_finite_coordinates':int((q.eligible_plotted & np.isfinite(q.umap_1) & np.isfinite(q.umap_2)).sum())})
        selection[h]=len(d)
    forest=pd.read_csv(DATA/'direct_disease_comparison_plot.csv');assert len(forest)==89
    for h in ['h1','h2','h4']:
        d=pd.read_csv(STATS/f'{h}_donor_coefficients.csv');assert len(d)==20 and d.estimable.all()
        if h=='h1':
            k=stats.kruskal(*[q.standardized_beta for _,q in d.groupby('donor_status')]);assert np.isclose(k.pvalue,primary[primary.hypothesis.eq('H1')].p_value.iloc[0])
    donor=pd.read_csv(DATA/'h3_donor_compartments.csv');h3=pd.read_parquet(DATA/'h3_analysis_objects.parquet')
    for compartment in ['near','reference']:
        agg=h3.groupby(['case_id','width_um'])[[f'n_{compartment}',f'{compartment}_area_um2']].sum();ref=donor.set_index(['case_id','width_um']).loc[agg.index];assert np.array_equal(agg[f'n_{compartment}'],ref[f'n_{compartment}']) and np.allclose(agg[f'{compartment}_area_um2'],ref[f'{compartment}_area_um2'])
    for r in plots.itertuples():
        for p in [r.figure,r.legend,*str(r.plot_data).split(';'),*str(r.statistics).split(';')]:
            if p:assert (ROOT/p).is_file(),p
        for fmt in ['png','pdf','svg']:assert (OUT/'figures'/f'{r.stem}.{fmt}').stat().st_size>0
        if not (DATA/f'{r.stem}_objects.csv').exists():continue
        d=pd.read_csv(DATA/f'{r.stem}_objects.csv');a=d.groupby('case_id')[['x','y']].mean();b=pd.read_csv(DATA/f'{r.stem}_donors.csv').set_index('case_id').loc[a.index];assert np.allclose(a[['x','y']],b[['x','y']]);zeros=pd.read_csv(DATA/f'{r.stem}_zero_counts.csv').set_index('donor_status')
        for state,z in d.groupby('donor_status'):
            assert zeros.loc[state,'both_zero']==(z.x.eq(0)&z.y.eq(0)).sum()
    states=json.loads((DATA/'binary_source_binding.json').read_text());assert sum(x['cells'] for x in states['per_donor'])==3199606 and sum(x['duplicate_coordinates'] for x in states['per_donor'])==0
    spot=pd.read_csv(DATA/'h2_geometry_spotcheck.csv'); assert len(spot)==9
    companion=pd.read_csv(STATS/'h1_companion_estimates.csv');diagnostics=pd.read_csv(STATS/'h1_companion_diagnostics.csv');assert len(companion)==20 and len(diagnostics)==12 and companion[['ratio','lower','upper']].notna().all().all()
    pd.DataFrame(cohorts).to_csv(OUT/'cohort_summary.csv',index=False)
    scripts={str(p.relative_to(ROOT)):sha(p) for p in sorted((ROOT/'scripts/research').glob('app_h1*20261104.*'))}
    validation={'status':'passed','release':APP.name,'primary_objects':selection,'n_donors':20,'figures':len(plots),'source_hashes':inputs,'script_hashes':scripts,'all_current_ids_counts_match_shared_table':True,'direct_plot_values':len(forest),'H4_release_state_binding':{'tissue_cells':3199606,'object_memberships':357658,'ambiguous_coordinate_keys':0},'h2_native_pixels_vs_vector_fraction_spotcheck':{'n':len(spot),'median_absolute_difference':float(spot.absolute_difference.median()),'max_absolute_difference':float(spot.absolute_difference.max())},'H1_companion_fits':len(diagnostics),'H1_companion_estimates':len(companion),'H1_companion_singular':diagnostics[diagnostics.singular][['kind','scope','n_objects','n_donors']].to_dict('records'),'branch_judgment':'not assigned'}
    (OUT/'validation.json').write_text(json.dumps(validation,indent=2)+'\n')

if __name__=='__main__':main()
