#!/usr/bin/env python3
"""Run established H1 statistics only on explicitly authorized, freshly recounted inputs.

No default source, no typing, no source changes, no INS endpoint, no Prism export.
Physical Islets and EndocrineClusters remain separate. Size strata are descriptive.
"""
from __future__ import annotations

import os
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/islet_updated_typing_mpl")
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from h1_updated_typing_methods_20261118 import (
    GROUPS, SIZE_BINS, COUNTS, AREAS, derive_measurements, eligibility_mask,
    fit_donor_associations, disease_comparisons, adjust_planned_families, protocol_skeleton,
)

CLASSES = ("Islet", "EndocrineCluster")
COLORS = {"ND": "#3778a8", "Aab+": "#c26736", "T1D": "#34854f"}
FAMILY_COLUMNS = ("scope", "variant", "endpoint", "test", "kind")


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    def default(x):
        if isinstance(x, (np.integer, np.floating, np.bool_)):
            return x.item()
        if isinstance(x, Path):
            return str(x)
        raise TypeError(type(x).__name__)
    Path(path).write_text(json.dumps(value, indent=2, default=default, allow_nan=True)+"\n")


def read_inputs(path):
    """Verify source selection before creating an output directory or fitting."""
    path = Path(path)
    protocol = json.loads((path/"input_protocol.json").read_text())
    selection = protocol.get("source_selection", {})
    if selection.get("authorized_for_analysis") is not True:
        raise ValueError("Source selection is pending; no hypothesis fits authorized")
    app = Path(selection["app_root"]).resolve()
    if app != Path(protocol["app_root"]).resolve():
        raise ValueError("Input source and authorized source selection differ")
    if sha(app/"uniform_release.json") != selection["uniform_release_sha256"]:
        raise ValueError("Selected release manifest changed after authorization")
    objects = derive_measurements(pd.read_parquet(path/"objects.parquet"))
    subtypes = derive_measurements(pd.read_parquet(path/"subtypes.parquet"))
    mapping = pd.read_csv(path/"subtype_mapping.csv")
    for frame in (objects, subtypes):
        frame["case_id"] = frame.case_id.astype(str)
        if frame.case_id.eq("78").any():
            raise ValueError("Excluded donor 78 in analysis inputs")
        if not set(frame.donor_status).issubset(GROUPS):
            raise ValueError("Unexpected disease group")
    if not objects.islet_id.is_unique or subtypes.duplicated(["islet_id", "subtype_id"]).any():
        raise ValueError("Duplicate object or object/subtype identities")
    if not mapping.subtype_id.is_unique or not mapping.mutually_exclusive_leaf.isin([True,False]).all():
        raise ValueError("Invalid exclusive subtype registry")
    if set(subtypes.subtype_id) != set(mapping.subtype_id):
        raise ValueError("Long counts and subtype registry disagree")
    expected = len(mapping)
    if not subtypes.groupby("islet_id").size().eq(expected).all() or set(subtypes.islet_id) != set(objects.islet_id):
        raise ValueError("Incomplete object-by-subtype grid")
    m = mapping.set_index("subtype_id")
    if not subtypes.subtype_family.eq(subtypes.subtype_id.map(m.subtype_family)).all():
        raise ValueError("Subtype family metadata differs from registry")
    reference = subtypes[subtypes.subtype_id.eq("all_immune")].set_index("islet_id").reindex(objects.islet_id)
    for col in [*COUNTS,*AREAS,"n_beta_core","beta_density_mm2"]:
        if not np.allclose(reference[col].to_numpy(float),objects[col].to_numpy(float),equal_nan=True):
            raise ValueError(f"Broad reference differs from object input: {col}")
    leaf_ids = set(mapping.loc[mapping.mutually_exclusive_leaf,"subtype_id"])
    leaves = subtypes[subtypes.subtype_id.isin(leaf_ids)]
    for col in COUNTS:
        summed=leaves.groupby("islet_id")[col].sum().reindex(objects.islet_id)
        if not np.array_equal(summed.to_numpy(),objects[col].to_numpy()):
            raise ValueError(f"Immune leaves do not partition broad counts: {col}")
    cohort=objects[["case_id","donor_status"]].drop_duplicates()
    if not cohort.case_id.is_unique:
        raise ValueError("Conflicting donor disease metadata")
    return protocol, objects, subtypes, mapping, cohort


def scope_for(mapping_row):
    if mapping_row.subtype_id == "all_immune":
        return "Broad immune"
    return "Immune subtypes" if mapping_row.mutually_exclusive_leaf else "Macrophage reference"


def planned_families(mapping):
    """Planned families depend on the bound taxonomy, never observed estimability."""
    leaves=int(mapping.mutually_exclusive_leaf.sum())
    tests=[("Welch ANOVA","omnibus"),("Welch t-test","pair"),("One-sample t-test","within"),
           ("Kruskal-Wallis","omnibus"),("Mann-Whitney U","pair"),("Wilcoxon signed-rank","within")]
    sizes={}
    for scope in ["Broad immune","Immune subtypes","Macrophage reference"]:
        endpoints_per_class=leaves if scope=="Immune subtypes" else 1
        variants=["field_adjusted","unadjusted"] + (["all_objects_field_adjusted"] if scope=="Broad immune" else [])
        for variant in variants:
            for test,kind in tests:
                sizes[(scope,variant,"beta_density_association",test,kind)] = len(CLASSES)*endpoints_per_class*(1 if kind=="omnibus" else 3)
        for endpoint in ["immune_density_core_mm2","immune_localization_fraction"]:
            for test,kind in tests:
                if kind=="within":
                    continue
                sizes[(scope,"beta_absent",endpoint,test,kind)] = endpoints_per_class*(1 if kind=="omnibus" else 3)
    return sizes


def fit_analyses(objects, subtypes, mapping, cohort):
    coefficients, model_inputs, values, tests, means, support = [], [], [], [], [], []
    for mr in mapping.itertuples(index=False):
        typed=subtypes[subtypes.subtype_id.eq(mr.subtype_id)]
        scope=scope_for(mr)
        variants=["field_adjusted","unadjusted"] + (["all_objects_field_adjusted"] if mr.subtype_id=="all_immune" else [])
        for physical in CLASSES:
            d=typed[typed.object_class.eq(physical)]
            for variant in variants:
                subset="all" if variant=="all_objects_field_adjusted" else "positive"
                keep=eligibility_mask(d,"regression",subset)
                meta={"object_class":physical,"subtype_id":mr.subtype_id,"subtype_label":mr.subtype_label,"scope":scope,"variant":variant,"endpoint":"beta_density_association","beta_subset":subset}
                co,used=fit_donor_associations(d[keep],variant!="unadjusted",meta,cohort)
                coefficients.append(co)
                if len(used):
                    model_inputs.append(used)
                available=co[co.estimable].copy()
                tt,gm=disease_comparisons(available,meta)
                if len(tt):
                    tests.append(tt)
                means.append(gm)
                values.append(co)
                for case in cohort.case_id:
                    local=d.case_id.eq(case)
                    support.append({**meta,"case_id":case,"source_objects":int(local.sum()),"eligible_objects":int((local&keep).sum()),"excluded_objects":int((local&~keep).sum()),"endpoint_specific_eligibility":True})
        # Existing approved Beta-absent follow-up is physical Islets only.
        d=typed[typed.object_class.eq("Islet")]
        for endpoint,rule in [("immune_density_core_mm2","core_density"),("immune_localization_fraction","allocation")]:
            keep=eligibility_mask(d,rule,"absent")
            selected=d[keep]
            meta={"object_class":"Islet","subtype_id":mr.subtype_id,"subtype_label":mr.subtype_label,"scope":scope,"variant":"beta_absent","endpoint":endpoint,"beta_subset":"absent"}
            dv=selected.groupby(["case_id","donor_status"],observed=True).agg(value=(endpoint,"mean"),n_objects=("islet_id","size")).reset_index()
            full=cohort.merge(dv,on=["case_id","donor_status"],how="left",validate="one_to_one")
            full["n_objects"]=full.n_objects.fillna(0).astype(int)
            full["estimable"]=full.value.notna()
            for key,value in meta.items():
                full[key]=value
            full["reason"]=np.where(full.estimable,"","No qualifying objects for this endpoint")
            values.append(full)
            tt,gm=disease_comparisons(full,meta)
            if len(tt):
                tests.append(tt[tt.kind.ne("within")])
            means.append(gm)
            for case in cohort.case_id:
                local=d.case_id.eq(case)&d.n_beta_core.eq(0)
                support.append({**meta,"case_id":case,"source_objects":int(local.sum()),"eligible_objects":int((local&keep).sum()),"excluded_objects":int((local&~keep).sum()),"endpoint_specific_eligibility":True})
    tests=pd.concat(tests,ignore_index=True) if tests else pd.DataFrame(columns=[*FAMILY_COLUMNS,"p_value","comparison","object_class","subtype_id","group_1","group_2"])
    tests=adjust_planned_families(tests,FAMILY_COLUMNS,planned_families(mapping))
    return {"donor_coefficients":pd.concat(coefficients,ignore_index=True),
            "model_inputs":pd.concat(model_inputs,ignore_index=True) if model_inputs else subtypes.iloc[:0].copy(),
            "donor_values":pd.concat(values,ignore_index=True),"tests":tests,
            "group_means":pd.concat(means,ignore_index=True),"support_and_exclusions":pd.DataFrame(support)}


def size_descriptives(subtypes):
    rows=[]
    for subset in ["all","positive","absent"]:
        keep=eligibility_mask(subtypes,"core_density",subset)&subtypes.object_class.isin(CLASSES)
        d=subtypes[keep]
        keys=["case_id","donor_status","object_class","size_bin","subtype_id","subtype_label","subtype_family"]
        for key,q in d.groupby(keys,observed=True,dropna=False):
            allocation=eligibility_mask(q,"allocation","all")
            row=dict(zip(keys,key))
            row.update(beta_subset=subset,n_objects_core_complete=len(q),n_core_cells=int(q.n_immune_core.sum()),
                       n_core_positive_objects=int(q.n_immune_core.gt(0).sum()),core_area_um2=float(q.core_area_um2.sum()),
                       core_density_area_weighted_mm2=float(q.n_immune_core.sum()*1e6/q.core_area_um2.sum()),
                       mean_object_core_density_mm2=float(q.immune_density_core_mm2.mean()),
                       n_defined_complete_allocations=int(allocation.sum()),
                       mean_allocation=float(q.loc[allocation,"immune_localization_fraction"].mean()))
            rows.append(row)
    return pd.DataFrame(rows)


def state_size_descriptives(input_dir, objects):
    path=Path(input_dir)/"states.parquet"
    if not path.exists():
        return pd.DataFrame()
    state=pd.read_parquet(path)
    if state.empty:
        return state
    keys=["islet_id","case_id","donor_status","object_class"]
    needed=keys+["core_complete","neighborhood_complete_20_corrected","n_beta_core","size_bin"]
    state["case_id"]=state.case_id.astype(str)
    state=state.merge(objects[needed],on=keys,validate="many_to_one")
    if not np.array_equal(state.n_positive+state.n_negative,state.n_call_flag_available) or (state.n_call_flag_available>state.n_cells).any():
        raise ValueError("State flag availability/counts do not reconcile")
    if (state[["n_positive","n_negative","n_call_flag_available","n_cells"]]<0).any().any():
        raise ValueError("Negative state counts")
    keep=state.core_complete.eq(True)&state.object_class.isin(CLASSES)
    keep &= state.compartment.eq("core") | (state.compartment.eq("peri")&state.neighborhood_complete_20_corrected.eq(True))
    state=state[keep].copy()
    state["beta_subset"]=np.where(state.n_beta_core.gt(0),"positive","absent")
    group=["case_id","donor_status","object_class","size_bin","beta_subset","subtype_id","state","compartment"]
    counts=state.groupby(group,observed=True,dropna=False)[["n_cells","n_call_flag_available","n_positive","n_negative"]].sum().reset_index()
    counts["positive_fraction_of_exported_calls"]=counts.n_positive/counts.n_call_flag_available.where(counts.n_call_flag_available>0)
    counts["exported_call_coverage"]=counts.n_call_flag_available/counts.n_cells.where(counts.n_cells>0)
    counts["coverage_definition"]="Availability of accepted binary export; not verification of raw measurement availability"
    return counts


def _plot_panel(ax, values, tests, title):
    pair=tests[tests.test.eq("Welch t-test")]
    participating=set(pair.group_1.dropna())|set(pair.group_2.dropna()) if len(pair) else set()
    groups=[g for g in GROUPS if g in participating]
    if not groups:
        ax.text(.5,.5,"No estimable disease comparison",ha="center",va="center",transform=ax.transAxes)
        ax.set_title(title);ax.set_axis_off();return
    extent=[0.]
    for i,group in enumerate(groups):
        y=values.loc[values.donor_status.eq(group)&values.estimable,"value"].dropna().to_numpy(float)
        ax.scatter(i+np.linspace(-.13,.13,len(y)),y,c=COLORS[group],s=30,zorder=3)
        mean=float(y.mean());margin=stats.t.ppf(.975,len(y)-1)*stats.sem(y)
        ax.errorbar(i+.18,mean,yerr=margin,fmt="_",ms=18,c="#222222",capsize=3,zorder=4)
        extent.extend([*y,mean-margin,mean+margin])
    low,high=min(extent),max(extent);span=max(high-low,1e-3);cursor=high+.10*span
    for row in pair[pair.p_adjusted<.05].itertuples():
        i,j=groups.index(row.group_1),groups.index(row.group_2)
        ax.plot([i,i,j,j],[cursor,cursor+.03*span,cursor+.03*span,cursor],c="#222222",lw=.8)
        star="***" if row.p_adjusted<.001 else "**" if row.p_adjusted<.01 else "*"
        ax.text((i+j)/2,cursor+.03*span,star,ha="center",va="bottom");cursor+=.18*span
    ax.axhline(0,c="#999999",ls="--",lw=.8)
    ax.set(xticks=range(len(groups)),xticklabels=groups,title=title,ylabel="Beta cells/mm² per percentage point\nof core immune allocation",ylim=(low-.10*span,cursor+.08*span),xlim=(-.4,len(groups)-.4))
    ax.spines[["top","right"]].set_visible(False)


def figures(results, output):
    output=Path(output);(output/"figures").mkdir(exist_ok=True)
    co,tests=results["donor_coefficients"],results["tests"]
    manifest=[]
    for stem,specs,title in [
        ("immune_location_donor_associations",[(physical,"all_immune",physical.replace("EndocrineCluster","Endocrine clusters")) for physical in CLASSES],"Immune localization and Beta-cell density"),
        ("macrophage_location_donor_associations",[("Islet",sid,label) for sid,label in [("mac_lgals3pos","Macrophage Gal3+"),("mac_lgals3neg","Macrophage Gal3-")] if sid in set(co.subtype_id)],"Macrophage localization in Beta-containing islets"),
    ]:
        if not specs:
            continue
        fig,axes=plt.subplots(1,len(specs),figsize=(6*len(specs),4.5),squeeze=False,layout="constrained")
        legends=[]
        for ax,(physical,sid,label) in zip(axes.flat,specs):
            c=co[co.object_class.eq(physical)&co.subtype_id.eq(sid)&co.variant.eq("field_adjusted")]
            t=tests[tests.object_class.eq(physical)&tests.subtype_id.eq(sid)&tests.variant.eq("field_adjusted")]
            _plot_panel(ax,c,t,label)
            support=c.assign(fit_objects=np.where(c.estimable,c.n_objects,0))
            n=support.groupby("donor_status").agg(estimable_donors=("estimable","sum"),available_objects=("n_objects","sum"),fit_objects=("fit_objects","sum")).to_dict("index")
            legends.append(label+": "+json.dumps(n)+". "+" ".join(f"{r.test}, {r.comparison}: p={r.p_value:.6g}, BH p={r.p_adjusted:.6g}." for r in t.itertuples()))
        fig.suptitle(title,fontsize=14)
        png=output/"figures"/(stem+".png")
        fig.savefig(png,dpi=180,bbox_inches="tight",facecolor="white")
        fig.savefig(png.with_suffix(".svg"),bbox_inches="tight",facecolor="white");plt.close(fig)
        legend=("Each point is one estimable donor coefficient, with equal donor weight in disease comparisons. Black marks show the disease-group arithmetic mean and its95% t confidence interval across donors. Available-object counts include nonestimable donors; fit-object counts include only objects in estimable donor fits. "
                "The within-donor model is Beta density ~ core immune allocation(%) + log1p independent20-100µm immune density, restricted to eligible Beta-positive, subtype-exposed objects. "
                "Physical object classes remain separate. Welch ANOVA and pairwise Welch t-tests compare disease means; rank tests are separate companions. "
                "Asterisks mark planned-family BH-adjusted Welch pairs(*p<.05,**p<.01,***p<.001). Unsupported comparisons remain absent rather than zero. "
                +" ".join(legends))
        png.with_name(stem+"_legend.txt").write_text(legend+"\n")
        manifest.append({"path":str(png.resolve()),"svg":str(png.with_suffix('.svg').resolve()),"legend":legend,"visually_reviewed":False})
    write_json(output/"figure_manifest.json",manifest)
    return manifest


def run(input_dir, output):
    input_dir,output=Path(input_dir),Path(output)
    if output.exists():
        raise FileExistsError("Use a fresh output directory; previous analyses are preserved")
    input_protocol,objects,subtypes,mapping,cohort=read_inputs(input_dir)
    output.mkdir(parents=True)
    for directory in ["data","statistics","audit"]:
        (output/directory).mkdir()
    protocol=protocol_skeleton()
    protocol.update(execution_status="SOURCE_BOUND_SPECIFICATION_WRITTEN_BEFORE_FITS",source_binding=input_protocol["source_selection"],
                    input_protocol=input_protocol,script_sha256=sha(Path(__file__)),
                    source_inputs_sha256={str(p.resolve()):sha(p) for p in [input_dir/"input_protocol.json",input_dir/"objects.parquet",input_dir/"subtypes.parquet",input_dir/"subtype_mapping.csv"]},
                    planned_families=[{"key":dict(zip(FAMILY_COLUMNS,key)),"slots":n} for key,n in planned_families(mapping).items()],
                    immune_subtype_mapping=mapping.to_dict("records"),
                    secondary_scope="All current disjoint immune leaves, field-adjusted and unadjusted, in both physical classes; pooled macrophages are a separate reference",
                    visualization_review="Generated figures need actual visual inspection before user delivery")
    write_json(output/"analysis_protocol.json",protocol)  # Must precede outcome fits.
    results=fit_analyses(objects,subtypes,mapping,cohort)
    for name,frame in results.items():
        if name=="model_inputs":
            frame.to_parquet(output/"data"/(name+".parquet"),index=False)
        elif name=="support_and_exclusions":
            frame.to_csv(output/"audit"/(name+".csv"),index=False)
        else:
            frame.to_csv(output/"statistics"/(name+".csv"),index=False)
    size_descriptives(subtypes).to_csv(output/"data/size_descriptives.csv",index=False)
    state=state_size_descriptives(input_dir,objects)
    state.to_csv(output/"data/state_size_descriptives.csv",index=False)
    manifest=figures(results,output)
    summary={"cohort_donors":len(cohort),"source_object_rows":len(objects),"immune_leaf_categories":int(mapping.mutually_exclusive_leaf.sum()),
             "donor_models":len(results["donor_coefficients"]),"estimable_donor_models":int(results["donor_coefficients"].estimable.sum()),
             "calculated_tests":len(results["tests"]),"figures":len(manifest),"hypothesis_source_modified":False,
             "size_stratum_inferential_tests":0,"state_inferential_tests":0,"Prism_exports":0,"figures_visually_reviewed":False}
    write_json(output/"analysis_summary.json",summary)
    return summary


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    args=parser.parse_args()
    print(json.dumps(run(args.inputs,args.output),indent=2))


if __name__=="__main__":
    main()
