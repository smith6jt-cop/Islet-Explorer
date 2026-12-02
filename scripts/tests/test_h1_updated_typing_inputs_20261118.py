"""Synthetic source-to-regional-recount checks; no scientific cohort is read."""
from pathlib import Path
import sys
import json
import gzip
import numpy as np
import pandas as pd
import pytest
from shapely.geometry import box,mapping
from shapely.affinity import scale

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"research"))
from h1_updated_typing_inputs_20261118 import donor,prove_geometry
from h1_updated_typing_methods_20261118 import build_immune_mapping


def source_fixture(tmp_path):
    app,old,edge,out=[tmp_path/p for p in ["app","old","edge","out"]]
    for p in [app/"cell_types",app/"gson",old/"gson",edge/"cells",edge/"objects",edge/"audits",out]:p.mkdir(parents=True,exist_ok=True)
    core=box(100,100,110,110);expanded=core.buffer(20);tissue=box(0,0,500,500)
    features=[]
    for name,g,kind in [("Islet_1",core,"Islet"),("Islet_1_exp20um",expanded,"IsletExpanded"),("Tissue",tissue,"Tissue")]:
        features.append({"type":"Feature","geometry":mapping(scale(g,xfact=1/.3774,yfact=1/.3774,origin=(0,0))),"properties":{"classification":{"name":kind},"object_class":"Islet","name":name}})
    for root in [app,old]:
        with gzip.open(root/"gson/0112.geojson.gz","wt") as stream:json.dump({"type":"FeatureCollection","features":features},stream)
    cells=pd.DataFrame({"case_id":112,"object_id":["macro","beta","b","t"],"phenotype":["Macrophage_LGALS3+","Beta cell","B cell","CD8a Tcell"],"cell_region":["core","core","peri","tissue"],"islet_name":["Islet_1","Islet_1","Islet_1",""] ,"x_um":[103,107,119,155],"y_um":[105,105,105,105],"Ki67_pos":pd.array([None,1,0,1],dtype="Int8")})
    cells.to_parquet(app/"cell_types/112.parquet",index=False)
    # A cached cell-edge flag must remove Beta from counts despite the saved
    # app's raw Beta count. Other eligible cells and the independently recounted
    # regional immune cell remain available for their appropriate summaries.
    pd.DataFrame({"object_id":cells.object_id,"cell_edge":[False,True,False,False],"nucleus_edge":False,"geometry_missing":False}).to_parquet(edge/"cells/112.parquet",index=False)
    record={"object_name":"Islet_1","core_complete":False,"exclusion_reason":"edge_member_cell","distance_to_image_edge_um":100.}
    for r in [20,100,250]:
        record[f"neighborhood_complete_{r}"]=True
        record[f"neighborhood_requested_area_{r}_um2"]=100.
        record[f"neighborhood_observed_area_{r}_um2"]=100.
    pd.DataFrame([record]).to_parquet(edge/"objects/112.parquet",index=False)
    (edge/"audits/112.json").write_text(json.dumps({"pixel_um":.3774}))
    pd.DataFrame([{"case_id":"112","islet_id":"112_Islet_1","total_cells_core":2,"total_cells_peri":1,"n_core_Macrophage_LGALS3+":1,"n_core_Beta cell":1}]).to_csv(app/"barlow_islet_features.csv",index=False)
    return app,old,edge,out


def test_fresh_uuid_counts_geometry_flags_and_state_unknowns(tmp_path):
    app,old,edge,out=source_fixture(tmp_path)
    labels=["Macrophage_LGALS3+","B cell","CD8a Tcell"]
    registry=build_immune_mapping(labels)
    audit=donor((str(app),str(old),str(edge),str(out),"112",labels,registry.to_dict("records"),"ND"))
    objects=pd.read_parquet(out/"per_donor/112_objects.parquet")
    row=objects.iloc[0]
    assert row.n_beta_core==0 and row.n_cells_core==1
    assert row.n_immune_core==1 and row.n_immune_peri==1 and row.n_immune_field20_100==1
    assert row.immune_localization_fraction==pytest.approx(.5)
    assert not row.core_complete and audit["image_edge_or_missing_geometry_excluded_cells"]==1
    state=pd.read_parquet(out/"per_donor/112_states.parquet")
    macro=state[(state.subtype_id=="mac_lgals3pos")&(state.compartment=="core")].iloc[0]
    assert macro.n_cells==1 and macro.n_call_flag_available==0
    assert macro.n_positive==0 and macro.n_negative==0
    memberships=pd.read_parquet(out/"per_donor/112_memberships.parquet")
    assert "beta" not in set(memberships.object_id)


def test_geometry_mismatch_refuses_stale_cached_eligibility(tmp_path):
    app,old,edge,out=source_fixture(tmp_path)
    p=old/"gson/0112.geojson.gz"
    with gzip.open(p,"rt") as stream:data=json.load(stream)
    data["features"][0]["geometry"]=mapping(box(1,1,2,2))
    with gzip.open(p,"wt") as stream:json.dump(data,stream)
    with pytest.raises(ValueError,match="geometry differs"):
        prove_geometry(app,old,"112")
