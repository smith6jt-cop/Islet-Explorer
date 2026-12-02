"""Synthetic ID joins and assay denominators for descriptive marker profiles."""
from pathlib import Path
import sys,json
import pandas as pd
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"research"))
from updated_typing_marker_profiles_20261118 import summarize,MARKERS


def fixture(tmp_path):
    inputs,source,out=[tmp_path/p for p in ["inputs","source","out"]]
    for p in [inputs,source/"by_case",out]:p.mkdir(parents=True,exist_ok=True)
    (source/"manifest.json").write_text(json.dumps({"status":"passed","canonical_root":str(tmp_path/"app")}))
    (inputs/"input_protocol.json").write_text(json.dumps({"app_root":str(tmp_path/"app"),"source_selection":{"authorized_for_analysis":True}}))
    pd.DataFrame({"islet_id":["a","a","b"],"object_id":["one","two","one"],"phenotype":["B cell"]*3,"case_id":["112"]*3,"compartment":["peri"]*3}).to_parquet(inputs/"memberships.parquet",index=False)
    pd.DataFrame({"islet_id":["a","b"],"donor_status":"ND","object_class":"Islet","size_bin":"<50 um","core_complete":True,"neighborhood_complete_20_corrected":True}).to_parquet(inputs/"objects.parquet",index=False)
    pd.DataFrame({"mutually_exclusive_leaf":[True],"raw_labels":[json.dumps(["B cell"])]}).to_csv(inputs/"subtype_mapping.csv",index=False)
    d=pd.DataFrame({"object_id":["one","two"],"phenotype":["B cell"]*2})
    for marker in MARKERS:
        d["pos__"+marker]=[1,0];d["measured__"+marker]=[True,False];d["scaled__"+marker]=[.5,np.nan]
    d.to_parquet(source/"by_case/112.parquet",index=False)
    return inputs,source,out


def test_peri_reuse_is_deduplicated_and_unmeasured_is_not_negative(tmp_path):
    inputs,source,out=fixture(tmp_path)
    result=summarize(inputs,source,out)
    donor=pd.read_csv(out/"donor_size_marker_profiles.csv")
    assert len(result)==len(MARKERS)
    assert donor.immune_cells.eq(2).all() and donor.binary_calls_with_measurement.eq(1).all()
    assert donor.positive_cells.eq(1).all() and donor.positive_proportion.eq(1).all()


def test_marker_source_from_another_generation_fails_closed(tmp_path):
    inputs,source,out=fixture(tmp_path)
    j=json.loads((source/"manifest.json").read_text());j["canonical_root"]=str(tmp_path/"other")
    (source/"manifest.json").write_text(json.dumps(j))
    with pytest.raises(ValueError,match="different generations"):summarize(inputs,source,out)


def test_missing_persistent_source_id_is_not_filled_with_zero(tmp_path):
    inputs,source,out=fixture(tmp_path)
    path=source/"by_case/112.parquet"
    d=pd.read_parquet(path);d.iloc[:1].to_parquet(path,index=False)
    with pytest.raises(ValueError,match="different typing"):summarize(inputs,source,out)
