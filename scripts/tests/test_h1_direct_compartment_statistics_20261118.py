"""Direct-density analysis safeguards; synthetic data only."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd
import pytest
from scipy import stats

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"research"))
import h1_direct_compartment_statistics_20261118 as direct
from h1_updated_typing_methods_20261118 import build_immune_mapping


def inputs_fixture(tmp_path,authorized=True):
    app=tmp_path/"synthetic_source";app.mkdir()
    release=app/"uniform_release.json";release.write_text('{"synthetic":true}\n')
    folder=tmp_path/"inputs";folder.mkdir()
    selection={"app_root":str(app),"uniform_release_sha256":hashlib.sha256(release.read_bytes()).hexdigest(),"authorized_for_analysis":authorized}
    (folder/"input_protocol.json").write_text(json.dumps({"app_root":str(app),"source_selection":selection}))
    labels=["CD8a Tcell","Macrophage_LGALS3+","Macrophage_LGALS3-"]
    mapping=build_immune_mapping(labels);mapping.to_csv(folder/"subtype_mapping.csv",index=False)
    objects=[];typed=[]
    for gi,group in enumerate(direct.GROUPS):
        for k in range(2):
            for physical in direct.CLASSES:
                for j in range(8):
                    case=str(100+gi*10+k)
                    core=[j%3,j%2,(j+k)%2];peri=[2,j%3,1];field=[j%3,2,1+k]
                    if j==0:core=peri=[0,0,0]
                    area=1000+100*j+50*gi+20*k
                    row=dict(case_id=case,donor_status=group,islet_id=f"{case}_{physical}_{j}",object_class=physical,
                             core_area_um2=area,peri_area_um2=2*area,field20_100_area_um2=4*area,
                             n_beta_core=0 if j in [0,5] else 3+j+gi+k,core_complete=True,
                             neighborhood_complete_20_corrected=j!=6,neighborhood_complete_100_corrected=j!=7,
                             n_immune_core=sum(core),n_immune_peri=sum(peri),n_immune_field20_100=sum(field))
                    objects.append(row)
                    for mr in mapping.to_dict("records"):
                        ix=[labels.index(label) for label in json.loads(mr["raw_labels"])]
                        typed.append({**row,**mr,"n_immune_core":sum(core[i] for i in ix),"n_immune_peri":sum(peri[i] for i in ix),"n_immune_field20_100":sum(field[i] for i in ix)})
    pd.DataFrame(objects).to_parquet(folder/"objects.parquet",index=False)
    pd.DataFrame(typed).to_parquet(folder/"subtypes.parquet",index=False)
    return folder


def test_matched_support_preserves_zero_immune_and_beta_objects(tmp_path):
    _,objects,typed,mapping,cohort=direct.read_source(inputs_fixture(tmp_path))
    keep=direct.common_support(objects)
    assert keep.sum()==72
    assert (keep&objects.n_immune_core.eq(0)&objects.n_immune_peri.eq(0)).sum()==12
    assert (keep&objects.n_beta_core.eq(0)).sum()==24
    long=direct.object_density_table(objects,typed,mapping)
    source_ids=set(objects.loc[keep,"islet_id"])
    for compartment in direct.REGIONS:
        assert set(long.loc[(long.subtype_id=='all_immune')&long.compartment.eq(compartment),'islet_id'])==source_ids
    assert set(long.loc[long.subtype_id=='beta_cells','islet_id'])==source_ids
    assert not any('fraction' in c or 'slope' in c for c in long)


def test_per_object_density_average_differs_from_area_weighted_sensitivity():
    long=pd.DataFrame(dict(case_id=['100','100'],donor_status='ND',object_class='Islet',scope='primary',subtype_id='all_immune',subtype_label='All immune',compartment='core',
                           islet_id=['a','b'],size_bin='<50 um',n_beta_core=[0,1],count=[1,0],area_um2=[100,900],density_mm2=[10000,0]))
    endpoint=long[direct.KEYS].drop_duplicates();cohort=long[['case_id','donor_status']].drop_duplicates()
    d=direct.donor_density_table(long,cohort,endpoint)
    assert d.mean_density.iloc[0]==5000
    assert d.area_weighted_density.iloc[0]==1000
    assert d.total_membership_count.iloc[0]==1 and d.n_zero.iloc[0]==1


def test_missing_size_bin_is_unknown_not_an_observed_zero(tmp_path):
    _,objects,typed,mapping,cohort=direct.read_source(inputs_fixture(tmp_path))
    long=direct.object_density_table(objects,typed,mapping)
    endpoints=direct.endpoint_registry(mapping)
    empty=direct.donor_density_table(long,cohort,endpoints,size='>=100 um')
    assert empty.n_objects.eq(0).all()
    assert empty.mean_density.isna().all() and empty.area_weighted_density.isna().all()


def test_region_specific_support_is_descriptive_and_larger_than_common(tmp_path):
    _,objects,typed,mapping,_=direct.read_source(inputs_fixture(tmp_path))
    assert direct.endpoint_support(objects,'core').sum()==96
    assert direct.endpoint_support(objects,'peri20').sum()==84
    assert direct.endpoint_support(objects,'field20_100').sum()==72
    long=direct.object_density_table(objects,typed,mapping,matched=False)
    assert long.support.eq('endpoint_specific').all()


def test_unavailable_welch_keeps_na_and_fixed_family_slots(tmp_path):
    _,objects,typed,mapping,cohort=direct.read_source(inputs_fixture(tmp_path))
    long=direct.object_density_table(objects,typed,mapping)
    donors=direct.donor_density_table(long,cohort,direct.endpoint_registry(mapping))
    # All CD8-density donor values become identical; no spurious p=1 or SE=0 test.
    donors.loc[donors.subtype_id=='cd8a_t_cell','mean_density']=0
    t=direct.density_tests(donors,3)
    unsupported=t[t.subtype_id=='cd8a_t_cell']
    assert unsupported.status.eq('not_estimable').all()
    assert unsupported[['p_value','p_adjusted','SE','lower','upper']].isna().all().all()
    assert len(t)==8*4+(3*3*2)*4
    assert set(t.loc[t.scope.eq('primary'),'planned_slots'])=={8,24}
    assert set(t.loc[t.scope.eq('secondary'),'planned_slots'])=={18,54}
    pair=t[t.status.eq('estimated')&t.test.eq('Welch t-test')].iloc[0]
    d=donors
    for c in direct.KEYS:d=d[d[c].eq(pair[c])]
    a=d.loc[d.donor_status.eq(pair.group_1),'mean_density'];b=d.loc[d.donor_status.eq(pair.group_2),'mean_density']
    reference=stats.ttest_ind(a,b,equal_var=False)
    assert pair.p_value==pytest.approx(reference.pvalue)
    assert pair.mean_A_minus_B==pytest.approx(a.mean()-b.mean())
    assert pair.ci_lower==pytest.approx(reference.confidence_interval().low)


def test_descriptive_spearman_has_rho_and_no_object_level_p(tmp_path):
    _,objects,typed,mapping,cohort=direct.read_source(inputs_fixture(tmp_path))
    long=direct.object_density_table(objects,typed,mapping)
    rho=direct.within_donor_correlations(long,cohort,direct.endpoint_registry(mapping))
    assert not any('p_value' in col for col in rho)
    assert rho.n_objects.eq(6).all()
    row=rho[rho.status.eq('estimated')].iloc[0]
    q=long
    for c in direct.KEYS:q=q[q[c].eq(row[c])]
    q=q[q.case_id.eq(row.case_id)]
    assert row.rho==pytest.approx(stats.spearmanr(q.density_mm2,q.beta_density_mm2).statistic)
    short=direct.within_donor_correlations(long[long.islet_id.str.endswith(('_0','_1','_2','_3'))],cohort,direct.endpoint_registry(mapping))
    assert short.rho.isna().all()


def test_welch_pair_retains_one_true_zero_group_against_variable_group(tmp_path):
    _,objects,typed,mapping,cohort=direct.read_source(inputs_fixture(tmp_path))
    long=direct.object_density_table(objects,typed,mapping)
    donors=direct.donor_density_table(long,cohort,direct.endpoint_registry(mapping))
    chosen=donors.subtype_id.eq('cd8a_t_cell')&donors.compartment.eq('core')&donors.object_class.eq('Islet')
    donors.loc[chosen&donors.donor_status.eq('ND'),'mean_density']=0.
    t=direct.density_tests(donors,3)
    selected=t[t.subtype_id.eq('cd8a_t_cell')&t.compartment.eq('core')&t.object_class.eq('Islet')]
    omnibus=selected[selected.test.eq('Welch ANOVA')].iloc[0]
    assert omnibus.status=='not_estimable' and pd.isna(omnibus.p_value)
    pair=selected[selected.comparison.eq('ND minus Aab+')].iloc[0]
    assert pair.status=='estimated' and pair.n_1==2 and pair.n_2==2
    a=donors.loc[chosen&donors.donor_status.eq('ND'),'mean_density']
    b=donors.loc[chosen&donors.donor_status.eq('Aab+'),'mean_density']
    reference=stats.ttest_ind(a,b,equal_var=False)
    assert pair.p_value==pytest.approx(reference.pvalue)
    assert pair.mean_A_minus_B==pytest.approx(-b.mean())


def test_source_authorization_and_fresh_output_guards(tmp_path):
    inputs=inputs_fixture(tmp_path,False);output=tmp_path/'result'
    with pytest.raises(ValueError,match='pending'):direct.run(inputs,output)
    assert not output.exists()
    output.mkdir()
    with pytest.raises(FileExistsError,match='fresh'):direct.run(inputs,output)


def test_fixture_run_freezes_protocol_and_has_single_beta_endpoint(tmp_path,monkeypatch):
    inputs=inputs_fixture(tmp_path);output=tmp_path/'result'
    original=direct.object_density_table
    def observed(*a,**kw):
        protocol=json.loads((output/'analysis_protocol.json').read_text())
        assert protocol['no_ratio_or_slope_endpoint']
        assert protocol['planned_families']['primary_omnibus']==8
        return original(*a,**kw)
    monkeypatch.setattr(direct,'object_density_table',observed)
    summary=direct.run(inputs,output)
    assert summary['matched_objects']==72
    assert summary['correlation_p_values']==0 and summary['size_tests']==0 and summary['Prism_exports']==0
    donors=pd.read_csv(output/'statistics/donor_densities.csv')
    beta=donors[donors.subtype_id=='beta_cells']
    assert len(beta)==6*2 and beta.compartment.eq('core').all()
    assert not beta.duplicated(['case_id','object_class']).any()
    tests=pd.read_csv(output/'statistics/disease_tests.csv')
    assert set(tests.test)=={'Welch ANOVA','Welch t-test'}
    assert set(tests.status).issubset({'estimated','not_estimable'})
    assert (output/'statistics/endpoint_support_sensitivity.csv').exists()
    size=pd.read_csv(output/'statistics/size_donor_densities.csv')
    assert set(size.beta_subset)=={'all','positive','absent'}
