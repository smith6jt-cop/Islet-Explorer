#!/usr/bin/env python3
"""Build H1–H4 inputs against the current cohort using scientific IDs and edge flags."""
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parents[2]
RUN=ROOT/'output/app_hypotheses_20261104'
OUT=RUN/'h1_h4'; DATA=OUT/'data'; GEOM=OUT/'geometry'


def edge_cells():
    paths=sorted((RUN/'shared/edge/cells').glob('*.parquet'))
    if len(paths)!=20:raise RuntimeError(f'{len(paths)} of 20 current edge cell files exist')
    return pd.concat([pd.read_parquet(p,columns=['case_id','object_id','edge_analysis_eligible']) for p in paths],ignore_index=True)


def objects():
    filename=next((p for p in [RUN/'shared/objects.parquet',RUN/'shared/object_measurements.parquet'] if p.is_file()),None)
    if filename is None:raise FileNotFoundError('Shared current object table is pending')
    d=pd.read_parquet(filename)
    d['case_id']=d.case_id.astype(int)
    metadata=pd.read_parquet(RUN/'shared/app_states.parquet')
    extra=[c for c in metadata if c not in d.columns]
    if extra:d=d.merge(metadata[['islet_id',*extra]],on='islet_id',validate='one_to_one',how='left')
    if len(d)!=4848 or d.case_id.nunique()!=20 or d.islet_id.duplicated().any():raise ValueError('Shared November object census differs')
    return d


def write_input(d,name):
    d.to_csv(DATA/f'{name}_analysis_objects.csv',index=False)
    d.to_parquet(DATA/f'{name}_analysis_objects.parquet',index=False)


def main():
    d=objects(); cells=edge_cells()
    if len(list(GEOM.glob('*_binding.json')))!=20:raise RuntimeError('Current geometry incomplete')
    complete=d.core_complete & d.neighborhood_complete_20 & d.neighborhood_complete_100
    d['log_area']=np.log(d.core_area_um2)
    d['log_area_ratio']=np.log(d.peri_area_um2/d.core_area_um2)
    d['log_nearby']=np.log1p(d.n_immune_nearby)
    d['log_field']=np.log1p(d.immune_density_field20_100_mm2)
    exposed=complete & d.n_immune_nearby.gt(0) & d.field20_100_area_um2.ge(1000) & np.isfinite(d.log_field)
    regions_complete=complete & d.field20_100_area_um2.ge(1000) & np.isfinite(d.immune_density_field20_100_mm2)
    d.loc[regions_complete].to_parquet(DATA/'h1_regional_scatter_objects.parquet',index=False)
    h1=d.loc[exposed].copy()
    assert np.allclose(h1.immune_localization_fraction,h1.n_immune_core/h1.n_immune_nearby)
    assert np.allclose(h1.beta_density_mm2,h1.n_beta_core*1e6/h1.core_area_um2)
    write_input(h1,'h1')
    coverage=pd.concat([pd.read_parquet(p) for p in GEOM.glob('*_coverage.parquet')],ignore_index=True)
    if 'core_perimeter_um' in h1:
        ref=h1[['islet_id','core_perimeter_um']].merge(coverage[['islet_id','core_perimeter_um']],on='islet_id');assert np.allclose(ref.core_perimeter_um_x,ref.core_perimeter_um_y,rtol=1e-5,atol=.05)
        coverage=coverage.drop(columns='core_perimeter_um')
    h2=h1.merge(coverage,on=['islet_id','case_id'],validate='one_to_one').dropna(subset=['coliv_coverage_2um']).copy()
    h2['core_density']=h2.n_immune_core*1e6/h2.core_area_um2
    h2['peri_density_log']=np.log1p(h2.n_immune_peri*1e6/h2.peri_area_um2)
    h2['log_perimeter']=np.log(h2.core_perimeter_um)
    h2['log_edge_distance']=np.log1p(h2.core_distance_to_tissue_edge_um.clip(lower=0))
    h2['log_density']=np.log1p(h2.core_density)
    write_input(h2,'h2')
    regions=pd.concat([pd.read_parquet(p) for p in GEOM.glob('*_regions.parquet')],ignore_index=True)
    mem=pd.concat([pd.read_parquet(p) for p in GEOM.glob('*_memberships.parquet')],ignore_index=True)
    mem=mem.merge(cells,on=['case_id','object_id'],validate='many_to_one',how='left');assert mem.edge_analysis_eligible.notna().all()
    ev=(mem[mem.edge_analysis_eligible].groupby(['islet_id','width_um','compartment']).size().unstack(fill_value=0).reset_index().rename(columns={'near':'n_near','reference':'n_reference'}))
    h3=regions[regions.status.eq('measured')].merge(h1,on=['islet_id','case_id'],validate='many_to_one').merge(ev,on=['islet_id','width_um'],how='left',validate='one_to_one')
    h3[['n_near','n_reference']]=h3[['n_near','n_reference']].fillna(0).astype(int)
    if not (h3.n_near+h3.n_reference<=h3.n_immune_core).all():raise ValueError('H3 event counts exceed eligible core immune inventory')
    for k in ['near','reference']:h3[k+'_density_mm2']=h3['n_'+k]*1e6/h3[k+'_area_um2']
    h3['difference_density_mm2']=h3.near_density_mm2-h3.reference_density_mm2
    write_input(h3,'h3')
    donor=h3.groupby(['case_id','donor_status','width_um']).agg(objects=('islet_id','size'),n_near=('n_near','sum'),n_reference=('n_reference','sum'),near_area_um2=('near_area_um2','sum'),reference_area_um2=('reference_area_um2','sum')).reset_index()
    for k in ['near','reference']:donor[k+'_density_mm2']=donor['n_'+k]*1e6/donor[k+'_area_um2']
    donor['difference_density_mm2']=donor.near_density_mm2-donor.reference_density_mm2
    donor.to_csv(DATA/'h3_donor_compartments.csv',index=False)
    binary=pd.read_parquet(DATA/'binary_source_memberships.parquet').merge(cells,on=['case_id','object_id'],validate='many_to_one',how='left')
    assert binary.edge_analysis_eligible.notna().all()
    binary=binary[binary.edge_analysis_eligible].copy()
    binary['macrophage']=binary.phenotype.str.contains('Macrophage',regex=False)
    binary['endocrine']=binary.phenotype.isin(['Alpha cell','Beta cell','Delta cell','CHGA+ hormone-negative'])
    groups=binary.groupby(['islet_id','cell_region']).size().unstack(fill_value=0)
    if {'n_cells_core','n_cells_peri'}.issubset(d):
        check=d.loc[complete,['islet_id','n_cells_core','n_cells_peri']].set_index('islet_id').join(groups).fillna(0)
        assert np.array_equal(check.n_cells_core,check.core) and np.array_equal(check.n_cells_peri,check.peri)
    variants={'primary':binary.ECAD_pos.eq(1)|binary.panCK_pos.eq(1),'CK19':binary.CK19_pos.eq(1),'all_exocrine':pd.Series(True,index=binary.index)}
    frames=[]
    for variant,epithelial in variants.items():
        b=binary.copy(); b['epithelial']=b.phenotype.eq('Exocrine') & epithelial
        for k in ['macrophage','epithelial','endocrine']:b[k+'_positive']=b[k]&b.LGALS3_pos.eq(1)
        count=b.groupby('islet_id')[['macrophage','epithelial','endocrine','macrophage_positive','epithelial_positive','endocrine_positive']].sum().add_prefix('n_').reset_index()
        v=d.loc[complete].merge(count,on='islet_id',how='left',validate='one_to_one'); v[count.columns[1:]]=v[count.columns[1:]].fillna(0).astype(int)
        v['positive_pool']=v.n_macrophage_positive+v.n_epithelial_positive
        v['myeloid_fraction']=v.n_macrophage_positive / v.positive_pool.replace(0,np.nan)
        for num,den in [('n_macrophage','myeloid_density_mm2'),('n_epithelial','epithelial_density_mm2'),('positive_pool','positive_pool_density_mm2'),('n_immune_nearby','immune_density_mm2')]:v[den]=v[num]*1e6/(v.core_area_um2+v.peri_area_um2)
        v['variant']=variant; frames.append(v)
    all_h4=pd.concat(frames,ignore_index=True); all_h4.to_parquet(DATA/'h4_complete_object_counts.parquet',index=False)
    write_input(all_h4[all_h4.positive_pool.gt(0)].copy(),'h4')
    d.groupby('donor_status').agg(objects=('islet_id','size'),donors=('case_id','nunique')).to_csv(DATA/'object_inventory.csv')
    print('H1/H2/H3/H4',len(h1),len(h2),len(h3[h3.width_um.eq(10)]),len(all_h4[all_h4.variant.eq('primary') & all_h4.positive_pool.gt(0)]),flush=True)

if __name__=='__main__':main()
