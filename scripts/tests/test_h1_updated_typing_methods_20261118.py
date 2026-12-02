"""Meaningful edge cases for source-independent updated-typing H1 adapters."""
from pathlib import Path
import sys
import json
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"research"))
from h1_updated_typing_methods_20261118 import (
    build_immune_mapping, derive_measurements, eligibility_mask,
    fit_donor_associations, disease_comparisons, adjust_planned_families,
    exclusive_state_census, protocol_skeleton,
)


def measurements():
    return derive_measurements(pd.DataFrame({
        "n_immune_core": [0, 1, 0], "n_immune_peri": [0, 3, 2], "n_immune_field20_100": [0, 2, 1],
        "core_area_um2": [100, 200, 300], "peri_area_um2": [200, 300, 400], "field20_100_area_um2": [500, 600, 700],
        "core_complete": [True, True, True], "neighborhood_complete_20_corrected": [False, True, True],
        "neighborhood_complete_100_corrected": [False, False, True], "n_beta_core": [0, 0, 2], "beta_density_mm2": [0, 0, 2e6/300],
    }))


def test_source_registry_has_exclusive_leaves_and_nonadditive_rollups():
    labels=["Hematopoietic CD45+", "CD8a Tcell", "CD4 Tcell", "B cell", "Macrophage_LGALS3+", "Macrophage_LGALS3-"]
    mapping=build_immune_mapping(labels)
    leaves=mapping[mapping.mutually_exclusive_leaf]
    assert [json.loads(x)[0] for x in leaves.raw_labels] == labels
    assert leaves.subtype_id.is_unique and len(leaves)==len(labels)
    assert set(mapping.loc[~mapping.mutually_exclusive_leaf,"subtype_id"])=={"all_immune","macrophage_all"}
    with pytest.raises(ValueError, match="Unregistered"):
        build_immune_mapping(["CD68+CD163+Macrophage_LGALS3+CD4+"])


def test_zero_pool_remains_undefined_but_measured_zero_density_is_valid():
    d=measurements()
    assert pd.isna(d.loc[0,"immune_localization_fraction"])
    assert d.loc[0,"immune_density_core_mm2"]==0
    assert d.loc[1,"immune_localization_fraction"]==.25
    assert d.loc[2,"immune_localization_fraction"]==0


def test_endpoint_support_does_not_drop_valid_beta_absent_core_zeros():
    d=measurements()
    assert eligibility_mask(d,"core_density","absent").tolist()==[True,True,False]
    assert eligibility_mask(d,"allocation","absent").tolist()==[False,True,False]
    assert eligibility_mask(d,"regression","positive").tolist()==[False,False,True]
    with pytest.raises(ValueError, match="Missing required"):
        eligibility_mask(d.drop(columns="neighborhood_complete_20_corrected"),"allocation")
    bad=d.copy();bad["core_complete"]="False"
    with pytest.raises(ValueError,match="explicit Boolean"):
        eligibility_mask(bad,"core_density")


def test_geometry_size_boundaries_and_zero_area_have_no_false_density():
    area=np.array([49.9,50,99.9,100])**2*np.pi/4
    d=pd.DataFrame({"core_area_um2":area,"peri_area_um2":1.,"field20_100_area_um2":1.,"n_immune_core":0,"n_immune_peri":0,"n_immune_field20_100":0})
    assert derive_measurements(d).size_bin.astype(str).tolist()==["<50 um","50-<100 um","50-<100 um",">=100 um"]
    d.loc[0,"core_area_um2"]=0
    assert pd.isna(derive_measurements(d).loc[0,"immune_density_core_mm2"])
    d.loc[0,"n_immune_core"]=1
    with pytest.raises(ValueError,match="zero observation area"):
        derive_measurements(d)


def synthetic_fit():
    x=np.array([0,.1,.3,.4,.7,.9])
    field=np.array([0,1,0,3,1,2.])
    return pd.DataFrame({"case_id":"112","donor_status":"ND","islet_id":[f"obj_{i}" for i in range(len(x))],"immune_localization_fraction":x,"immune_density_field20_100_mm2":field,"beta_density_mm2":100+4*(100*x)+7*np.log1p(field)})


def test_known_common_unit_field_adjusted_slope_and_empty_donor_accounting():
    d=synthetic_fit()
    cohort=pd.DataFrame({"case_id":["112","6232"],"donor_status":["ND","ND"]})
    co,used=fit_donor_associations(d,True,{"variant":"field_adjusted"},cohort)
    assert co.loc[co.case_id=="112","value"].iloc[0]==pytest.approx(4)
    assert co.loc[co.case_id=="112","independent_slope"].iloc[0]==pytest.approx(4)
    assert not co.loc[co.case_id=="6232","estimable"].iloc[0]
    assert len(used)==len(d)
    with pytest.raises(ValueError,match="duplicate physical"):
        fit_donor_associations(pd.concat([d,d.iloc[[0]]]),True)


def test_constant_response_is_algebraic_zero_without_individual_certainty():
    d=synthetic_fit();d.beta_density_mm2=0
    co,_=fit_donor_associations(d,True)
    assert co.estimable.iloc[0] and co.response_constant.iloc[0]
    assert co.value.iloc[0]==pytest.approx(0,abs=1e-12)
    assert co[["SE","lower","upper"]].isna().all().all()


def test_rank_deficient_exposure_is_unestimable_and_constant_field_omitted():
    d=synthetic_fit();d.immune_density_field20_100_mm2=0
    co,_=fit_donor_associations(d,True)
    assert co.estimable.iloc[0] and not co.field_adjustment_active.iloc[0]
    d.immune_localization_fraction=.5
    co,_=fit_donor_associations(d,True)
    assert not co.estimable.iloc[0] and pd.isna(co.value.iloc[0])


def test_disease_comparison_one_value_per_donor_and_sparse_group_not_fabricated():
    values=pd.DataFrame({"case_id":["1","2","3","4","5"],"donor_status":["ND","ND","Aab+","Aab+","T1D"],"value":[1,2,3,4,5]})
    tests,means=disease_comparisons(values,include_rank=False)
    assert set(tests.test).issubset({"Welch t-test","One-sample t-test"})
    assert not tests.test.eq("Welch ANOVA").any()
    assert means.loc[means.donor_status=="T1D","n_donors"].iloc[0]==1
    with pytest.raises(ValueError,match="one value per donor"):
        disease_comparisons(pd.concat([values,values.iloc[[0]]]))


def test_all_constant_donor_comparisons_are_not_reported_as_p_one():
    values=pd.DataFrame({"case_id":["1","2","3","4","5","6"],"donor_status":["ND","ND","Aab+","Aab+","T1D","T1D"],"value":0.})
    tests,means=disease_comparisons(values)
    assert tests.empty
    assert means["mean"].eq(0).all()


def test_planned_bh_retains_unsupported_slots_and_separates_rank_families():
    t=pd.DataFrame({"scope":"leaf","test":["Welch t-test","Welch t-test","Mann-Whitney U"],"p_value":[.01,np.nan,.02]})
    out=adjust_planned_families(t,["scope","test"],{("leaf","Welch t-test"):3,("leaf","Mann-Whitney U"):3})
    assert out.p_adjusted.iloc[0]==pytest.approx(.03)
    assert pd.isna(out.p_adjusted.iloc[1])
    assert out.p_adjusted.iloc[2]==pytest.approx(.06)
    with pytest.raises(ValueError,match="Test type"):
        adjust_planned_families(t,["scope"],{("leaf",):3})


def test_joint_identity_state_census_is_partition_and_missing_not_negative():
    cells=pd.DataFrame({"case_id":"112","donor_status":"ND","object_id":["a","b","c","d"],"phenotype":["Macrophage_LGALS3+"]*3+["B cell"],"Ki67_pos":[0,1,np.nan,0],"CD44_pos":[1,1,1,0]})
    census=exclusive_state_census(cells,state_cols=["Ki67_pos","CD44_pos"])
    assert census.cells.sum()==len(cells)
    assert census.proportion.sum()==pytest.approx(1)
    assert census.loc[census.Ki67_pos=="uncallable","cells"].sum()==1
    assert census.loc[census.Ki67_pos=="negative","cells"].sum()==2
    with pytest.raises(ValueError,match="Duplicate physical"):
        exclusive_state_census(pd.concat([cells,cells.iloc[[0]]]))


def test_protocol_does_not_bind_a_stale_source_or_authorize_new_size_tests():
    p=protocol_skeleton()
    assert p["source_binding"] is None
    assert p["execution_status"]=="UNBOUND_NO_COHORT_FITS"
    assert "Descriptive" in p["size"]["scope"]
