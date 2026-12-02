"""Source-binding and complete-run fixtures only; no project cohort is fitted."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
import pandas as pd
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"research"))
import h1_updated_typing_statistics_20261118 as analysis
from h1_updated_typing_methods_20261118 import build_immune_mapping,derive_measurements


def make_inputs(tmp_path,authorized=True):
    app=tmp_path/"synthetic_source";app.mkdir()
    manifest=app/"uniform_release.json";manifest.write_text('{"status":"synthetic fixture only"}\n')
    source={"app_root":str(app),"authorized_for_analysis":authorized,"uniform_release_sha256":hashlib.sha256(manifest.read_bytes()).hexdigest(),"user_response":"Synthetic fixture authorization; no real donor data"}
    folder=tmp_path/"inputs";folder.mkdir()
    (folder/"input_protocol.json").write_text(json.dumps({"app_root":str(app),"source_selection":source}))
    labels=["CD8a Tcell","Macrophage_LGALS3+","Macrophage_LGALS3-"]
    mapping=build_immune_mapping(labels)
    mapping.to_csv(folder/"subtype_mapping.csv",index=False)
    rows=[];long=[];states=[]
    for gi,group in enumerate(analysis.GROUPS):
        for k in range(2):
            case=str(100+gi*10+k)
            for physical in analysis.CLASSES:
                for j in range(8):
                    diameter=[40,70,120][j%3]
                    area=np.pi*diameter**2/4
                    core=[j%3,(j+k)%2,int(j>2)]
                    if j>=6:
                        core=[0,j%2,0]
                    peri=[2+(j%2),3,2]
                    field=[1+j%3,2+j%2,3]
                    row={"case_id":case,"donor_status":group,"islet_id":f"{case}_{physical}_{j}","object_class":physical,
                         "core_area_um2":area,"peri_area_um2":area*2,"field20_100_area_um2":area*4,
                         "core_complete":True,"neighborhood_complete_20_corrected":True,"neighborhood_complete_100_corrected":j<6,
                         "n_beta_core":int(8+gi+j+k) if j<6 else 0,"n_immune_core":sum(core),"n_immune_peri":sum(peri),"n_immune_field20_100":sum(field)}
                    row["beta_density_mm2"]=row["n_beta_core"]*1e6/area
                    rows.append(row)
                    for mr in mapping.to_dict("records"):
                        labs=json.loads(mr["raw_labels"])
                        indices=[labels.index(label) for label in labs]
                        long.append({**row,**mr,"n_immune_core":sum(core[i] for i in indices),"n_immune_peri":sum(peri[i] for i in indices),"n_immune_field20_100":sum(field[i] for i in indices)})
                        if mr["mutually_exclusive_leaf"]:
                            count=sum(core[i] for i in indices)
                            states.append({**{key:row[key] for key in ["case_id","donor_status","islet_id","object_class"]},"subtype_id":mr["subtype_id"],"state":"Ki67_pos","compartment":"core","n_cells":count,"n_call_flag_available":count,"n_positive":count%2,"n_negative":count-count%2})
    derive_measurements(pd.DataFrame(rows)).to_parquet(folder/"objects.parquet",index=False)
    derive_measurements(pd.DataFrame(long)).to_parquet(folder/"subtypes.parquet",index=False)
    pd.DataFrame(states).to_parquet(folder/"states.parquet",index=False)
    return folder


def test_pending_authorization_refuses_before_output_or_fit(tmp_path,monkeypatch):
    inputs=make_inputs(tmp_path,False)
    output=tmp_path/"result"
    monkeypatch.setattr(analysis,"fit_analyses",lambda *a:pytest.fail("Pending source triggered fit"))
    with pytest.raises(ValueError,match="pending"):
        analysis.run(inputs,output)
    assert not output.exists()


def test_changed_source_manifest_refuses_binding(tmp_path):
    inputs=make_inputs(tmp_path)
    (tmp_path/"synthetic_source/uniform_release.json").write_text("{}")
    with pytest.raises(ValueError,match="manifest changed"):
        analysis.read_inputs(inputs)


def test_bad_leaf_partition_or_missing_grid_is_rejected(tmp_path):
    inputs=make_inputs(tmp_path)
    d=pd.read_parquet(inputs/"subtypes.parquet")
    d.loc[d.subtype_id.eq("mac_lgals3pos"),"n_immune_core"]+=1
    d.to_parquet(inputs/"subtypes.parquet",index=False)
    with pytest.raises(ValueError,match="do not partition"):
        analysis.read_inputs(inputs)


def test_fresh_output_required(tmp_path):
    inputs=make_inputs(tmp_path)
    output=tmp_path/"result";output.mkdir()
    with pytest.raises(FileExistsError,match="fresh"):
        analysis.run(inputs,output)


def test_fixture_run_freezes_before_fit_and_preserves_endpoint_eligibility(tmp_path,monkeypatch):
    inputs=make_inputs(tmp_path)
    output=tmp_path/"result"
    original=analysis.fit_analyses
    def observed(*args):
        protocol=json.loads((output/"analysis_protocol.json").read_text())
        assert protocol["source_binding"]["authorized_for_analysis"] is True
        assert protocol["planned_families"]
        return original(*args)
    monkeypatch.setattr(analysis,"fit_analyses",observed)
    summary=analysis.run(inputs,output)
    assert summary["size_stratum_inferential_tests"]==0
    assert summary["state_inferential_tests"]==0
    assert summary["Prism_exports"]==0
    co=pd.read_csv(output/"statistics/donor_coefficients.csv")
    assert set(co.object_class)==set(analysis.CLASSES)
    assert co.loc[co.subtype_id.ne("all_immune"),"variant"].isin(["field_adjusted","unadjusted"]).all()
    values=pd.read_csv(output/"statistics/donor_values.csv")
    absent=values[values.variant.eq("beta_absent")]
    assert absent.object_class.eq("Islet").all()
    assert absent.n_objects.eq(2).all()  # Both lack100um support; absence endpoints retain them.
    zero=absent[absent.subtype_id.eq("cd8a_t_cell")&absent.endpoint.eq("immune_density_core_mm2")]
    assert zero.value.eq(0).all() and zero.estimable.all()
    tests=pd.read_csv(output/"statistics/tests.csv")
    assert tests.p_value.notna().all() and tests.p_adjusted.notna().all()
    assert "size_bin" not in tests
    planned=json.loads((output/"analysis_protocol.json").read_text())["planned_families"]
    leaf_pairs=[p for p in planned if p["key"]=={"scope":"Immune subtypes","variant":"field_adjusted","endpoint":"beta_density_association","test":"Welch t-test","kind":"pair"}]
    assert leaf_pairs[0]["slots"]==2*3*3
    assert (output/"data/model_inputs.parquet").exists()
    assert len(list((output/"figures").glob("*.png")))==2
    states=pd.read_csv(output/"data/state_size_descriptives.csv")
    assert (states.n_positive+states.n_negative).eq(states.n_call_flag_available).all()


def test_sparse_models_do_not_shrink_declared_families(tmp_path):
    inputs=make_inputs(tmp_path)
    protocol,objects,subtypes,mapping,cohort=analysis.read_inputs(inputs)
    subtypes.loc[subtypes.subtype_id.eq("mac_lgals3pos"),"immune_localization_fraction"]=0.
    result=analysis.fit_analyses(objects,subtypes,mapping,cohort)
    co=result["donor_coefficients"]
    assert not co.loc[co.subtype_id.eq("mac_lgals3pos"),"estimable"].any()
    tests=result["tests"]
    leaf=tests[tests.scope.eq("Immune subtypes")&tests.variant.eq("field_adjusted")&tests.test.eq("Welch t-test")]
    assert leaf.planned_slots.eq(18).all()
