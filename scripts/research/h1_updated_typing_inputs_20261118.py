#!/usr/bin/env python3
"""Recount H1 inputs from an explicitly selected typing generation.

Only historical GEOMETRY/edge flags can be reused. No old outcome, immune count,
field density, anonymous-row join, or old embedding is used as a new measurement.
This prepares data; it does not fit hypotheses or alter app/source data.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import os
from pathlib import Path
import sys
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import pandas as pd
import shapely
from shapely import STRtree

from h1_features_20261022 import geometry, density, union_local
from h1_updated_typing_methods_20261118 import build_immune_mapping, derive_measurements

REPO=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(REPO/"scripts/uniform/typing"))
from codex_typing import LEGACY_MACROPHAGE_LABELS

ENDO={"beta":"Beta cell","alpha":"Alpha cell","delta":"Delta cell","chga_hormone_negative":"CHGA+ hormone-negative"}
STATES=["Ki67_pos","CD44_pos","NaKATPase_pos","BActin_pos","KRT14_pos"]


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream,"sha256").hexdigest()


def canonical_labels(labels):
    return [LEGACY_MACROPHAGE_LABELS.get(str(label),str(label)) for label in labels]


def prove_geometry(current, historical, case):
    now,expanded,tissue,invalid,path=geometry(current,int(case))
    old,old_expanded,old_tissue,_,old_path=geometry(historical,int(case))
    if set(now)!=set(old) or not tissue.equals(old_tissue):
        raise ValueError(f"{case}: cached acquisition eligibility belongs to different geometry")
    for name,(kind,core) in now.items():
        if kind!=old[name][0] or not core.equals(old[name][1]) or not expanded[name].equals(old_expanded[name]):
            raise ValueError(f"{case}/{name}: cached core/band geometry differs")
    return now,expanded,tissue,invalid,{"current_geometry_sha256":sha(path),"historical_geometry_sha256":sha(old_path),"all_core_band_tissue_geometries_equal":True}


def donor(args):
    app,historical,edge,out,case,registry,mapping_records,status=args
    app,historical,edge,out=map(Path,[app,historical,edge,out])
    path=app/"cell_types"/f"{case}.parquet"
    cells=pd.read_parquet(path)
    if cells.object_id.duplicated().any() or set(cells.case_id.astype(str))!={case} or case=="78":
        raise ValueError(f"{case}: source cell identity/cohort error")
    cells["case_id"]=case
    cells["source_phenotype"]=cells.phenotype
    cells["phenotype"]=canonical_labels(cells.phenotype)
    flags_path=edge/"cells"/f"{case}.parquet"
    flags=pd.read_parquet(flags_path)
    if flags.object_id.duplicated().any():raise ValueError("Duplicate cached segmentation IDs")
    geom_flags=["object_id","cell_edge","nucleus_edge","geometry_missing"]
    joined=cells.merge(flags[geom_flags],on="object_id",how="left",validate="one_to_one")
    if joined[geom_flags[1:]].isna().any().any():raise ValueError(f"{case}: no geometry record for a current cell")
    keep=~joined[geom_flags[1:]].astype(bool).any(axis=1).to_numpy()
    cores,expanded,tissue,invalid,proof=prove_geometry(app,historical,case)
    epath=edge/"objects"/f"{case}.parquet"
    e=pd.read_parquet(epath).set_index("object_name")
    if not set(cores).issubset(e.index):raise ValueError("Current objects lack original preclip eligibility")
    audit_path=edge/"audits"/f"{case}.json"
    calibration=json.loads(audit_path.read_text())
    pixel_area=float(calibration["pixel_um"])**2
    feature_path=app/"barlow_islet_features.csv"
    feature=pd.read_csv(feature_path,dtype={"case_id":str}).query("case_id == @case").set_index("islet_id")
    label=cells.phenotype.to_numpy(str)
    immune=np.isin(label,registry)
    current_core=cells.cell_region.eq("core").to_numpy()
    owner=cells.islet_name.fillna("").astype(str).to_numpy()
    points=shapely.points(cells[["x_um","y_um"]].to_numpy(float))
    tree=STRtree(points)
    expanded_array=np.array(list(expanded.values()),dtype=object)
    expanded_tree=STRtree(expanded_array)
    rows,subtypes,states,members=[],[],[],[]
    for name,(kind,core) in cores.items():
        key=f"{case}_{name}"
        band=expanded[name].difference(core)
        raw_core=np.flatnonzero(current_core & (owner==name))
        raw_peri=tree.query(band,predicate="covers")
        raw_peri=raw_peri[~current_core[raw_peri]]
        if key in feature.index:
            f=feature.loc[key]
            if (len(raw_core),len(raw_peri))!=(int(f.total_cells_core),int(f.total_cells_peri)):
                raise ValueError(f"{key}: source drilldown counts and current UUID geometry differ")
            for phenotype in set(cells.source_phenotype.iloc[raw_core]):
                if int((cells.source_phenotype.iloc[raw_core]==phenotype).sum())!=int(f["n_core_"+phenotype]):
                    raise ValueError(f"{key}: source phenotype count mismatch")
        ci,pi=raw_core[keep[raw_core]],raw_peri[keep[raw_peri]]
        outer=core.buffer(100)
        ring=outer.difference(core.buffer(20)).intersection(tissue)
        ring=ring.difference(union_local(expanded_tree,expanded_array,outer))
        fi=tree.query(ring,predicate="covers") if not ring.is_empty else np.array([],int)
        fi=fi[keep[fi]]
        count=[int(immune[ix].sum()) for ix in [ci,pi,fi]]
        row={"case_id":case,"donor_status":status,"islet_id":key,"object_name":name,"object_class":kind,
             "in_source_feature_table":key in feature.index,"core_area_um2":core.area,"peri_area_um2":band.area,
             "field20_100_area_um2":ring.area,"core_perimeter_um":core.length,"centroid_x_um":core.centroid.x,"centroid_y_um":core.centroid.y,
             "n_cells_core":len(ci),"n_cells_peri":len(pi),"n_endocrine_core":int(np.isin(label[ci],list(ENDO.values())).sum()),
             "n_immune_core":count[0],"n_immune_peri":count[1],"n_immune_field20_100":count[2],"pixel_area_um2":pixel_area}
        for col in ["core_complete","exclusion_reason","distance_to_image_edge_um"]:
            row[col]=e.at[name,col]
        for radius in [20,100,250]:
            col=f"neighborhood_complete_{radius}"
            missing=max(0.,float(e.at[name,f"neighborhood_requested_area_{radius}_um2"])-float(e.at[name,f"neighborhood_observed_area_{radius}_um2"]))
            row[col]=bool(e.at[name,col]);row[col+"_corrected"]=bool(row[col] or missing<=pixel_area)
            row[f"missing_{radius}um_area_um2"]=missing
        for token,phenotype in ENDO.items():
            n=int((label[ci]==phenotype).sum());row[f"n_{token}_core"]=n;row[f"{token}_density_mm2"]=density(n,core.area)
        row["beta_presence"]=int(row["n_beta_core"]>0)
        rows.append(row)
        for m in mapping_records:
            mask=np.isin(label,json.loads(m["raw_labels"]))
            values=[int(mask[ix].sum()) for ix in [ci,pi,fi]]
            subtypes.append({**row,**m,"n_immune_core":values[0],"n_immune_peri":values[1],"n_immune_field20_100":values[2]})
            if m["mutually_exclusive_leaf"]:
                for state in [s for s in STATES if s in cells]:
                    finite=cells[state].isin([0,1]).to_numpy()
                    if not cells.loc[~cells[state].isna(),state].isin([0,1]).all():raise ValueError("Nonbinary source state")
                    for compartment,indices in [("core",ci),("peri",pi)]:
                        ids=indices[mask[indices]]
                        positive=cells[state].eq(1).fillna(False).to_numpy(bool)
                        negative=cells[state].eq(0).fillna(False).to_numpy(bool)
                        states.append({"case_id":case,"donor_status":status,"islet_id":key,"object_class":kind,"subtype_id":m["subtype_id"],"state":state,"compartment":compartment,
                                       "n_cells":len(ids),"n_call_flag_available":int(finite[ids].sum()),"n_positive":int(positive[ids].sum()),"n_negative":int(negative[ids].sum())})
        for comp,indices in [("core",ci),("peri",pi)]:
            z=cells.iloc[indices][["object_id","phenotype",*[s for s in STATES if s in cells]]].copy()
            z["case_id"]=case;z["islet_id"]=key;z["compartment"]=comp;members.append(z)
    data=derive_measurements(pd.DataFrame(rows))
    typed=derive_measurements(pd.DataFrame(subtypes))
    # Only leaf categories enter an additive cell count; aggregates are references.
    leaves=typed[typed.mutually_exclusive_leaf]
    for col in ["n_immune_core","n_immune_peri","n_immune_field20_100"]:
        check=leaves.groupby("islet_id")[col].sum().reindex(data.islet_id)
        if not np.array_equal(check.to_numpy(),data[col].to_numpy()):raise ValueError(f"Nonexclusive immune counts: {col}")
    folder=out/"per_donor";folder.mkdir(exist_ok=True)
    data.to_parquet(folder/f"{case}_objects.parquet",index=False)
    typed.to_parquet(folder/f"{case}_subtypes.parquet",index=False)
    pd.DataFrame(states).to_parquet(folder/f"{case}_states.parquet",index=False)
    pd.concat(members,ignore_index=True).to_parquet(folder/f"{case}_memberships.parquet",index=False)
    return {"case_id":case,"current_cells":len(cells),"image_edge_or_missing_geometry_excluded_cells":int((~keep).sum()),"objects":len(data),"source_feature_objects":len(feature),"geometry_repairs_in_memory":invalid,
            "input_sha256":{str(p.resolve()):sha(p) for p in [path,flags_path,epath,audit_path]},**proof}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--app-root",type=Path,required=True)
    p.add_argument("--geometry-baseline",type=Path,required=True)
    p.add_argument("--edge-root",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--source-selection-record",type=Path,required=True,help="Human source selection/acceptance recorded for this continuation")
    p.add_argument("--workers",type=int,default=2)
    a=p.parse_args()
    selection=json.loads(a.source_selection_record.read_text())
    if Path(selection["app_root"]).resolve()!=a.app_root.resolve() or selection["uniform_release_sha256"]!=sha(a.app_root/"uniform_release.json"):
        raise ValueError("Selected source differs from the recorded binding")
    if not selection.get("authorized_for_analysis"):raise ValueError("Analysis source selection is still pending")
    if a.output.exists():raise FileExistsError("Use a fresh output directory; existing analyses are preserved")
    a.output.mkdir(parents=True)
    release=json.loads((a.app_root/"uniform_release.json").read_text())
    immune=list(dict.fromkeys(canonical_labels(release["label_groups"]["immune"])))
    macros=list(dict.fromkeys(canonical_labels(release["label_groups"]["macrophages"])))
    mapping=build_immune_mapping(immune,macros)
    mapping.to_csv(a.output/"subtype_mapping.csv",index=False)
    f=pd.read_csv(a.app_root/"barlow_islet_features.csv",dtype={"case_id":str})
    cohort=f[["case_id","donor_status"]].drop_duplicates()
    if len(cohort)!=20 or not cohort.case_id.is_unique or cohort.case_id.eq("78").any():raise ValueError("Incorrect cohort")
    protocol={"app_root":str(a.app_root.resolve()),"source_selection":selection,"geometry_only_cache_reuse":True,"prior_counts_reused":False,"one_pixel_area_tolerance_preserved":True,
              "all_physical_core_objects_retained_for_endpoint_specific_eligibility":True,"states":"Existing binary calls, no new positivity thresholds; availability of exported flags is not proof raw values were measured",
              "no_hypothesis_fits":True,"no_Prism_exports":True,"script_sha256":sha(Path(__file__))}
    (a.output/"input_protocol.json").write_text(json.dumps(protocol,indent=2)+"\n")
    jobs=[(str(a.app_root),str(a.geometry_baseline),str(a.edge_root),str(a.output),r.case_id,immune,mapping.to_dict("records"),r.donor_status) for r in cohort.itertuples(index=False)]
    with ProcessPoolExecutor(a.workers) as pool:
        audits=list(pool.map(donor,jobs))
    for name in ["objects","subtypes","states","memberships"]:
        d=pd.concat([pd.read_parquet(a.output/"per_donor"/f"{r.case_id}_{name}.parquet") for r in cohort.itertuples(index=False)],ignore_index=True)
        d.to_parquet(a.output/f"{name}.parquet",index=False)
    (a.output/"source_audits.json").write_text(json.dumps(audits,indent=2)+"\n")
    print(json.dumps({"donors":len(audits),"cells":sum(v["current_cells"] for v in audits),"geometry_equal_all_donors":all(v["all_core_band_tissue_geometries_equal"] for v in audits),"hypothesis_fits":0},indent=2))


if __name__=="__main__":main()
