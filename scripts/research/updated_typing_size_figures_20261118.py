#!/usr/bin/env python3
"""Descriptive size/type/binary-state figures from explicitly bound H1 inputs.

No inferential tests, state thresholding, source relabeling or Prism exports.
Physical Islets and EndocrineClusters stay separate. Empty size populations
remain undefined; zero-event densities are retained only when core area exists.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/islet-updated-size-figures-mpl")
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

SIZES = ["<50 um", "50-<100 um", ">=100 um"]
GROUPS = ["ND", "Aab+", "T1D"]
CLASSES = ["Islet", "EndocrineCluster"]
CLASS_TEXT = {"Islet": "Physical islets", "EndocrineCluster": "Physical endocrine clusters"}
COLOR_LIST = ["#999999", "#56B4E9", "#0072B2", "#CC79A7", "#E69F00", "#009E73", "#80BFA5"]


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def pretty_size(value):
    return value.replace("50-<100", "50–<100").replace(">=100", "≥100").replace("um", "µm")


def save(fig, path, legend):
    for ext in ["png", "svg"]:
        fig.savefig(path.with_suffix("."+ext), dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    path.with_name(path.name+"_legend.txt").write_text(legend+"\n")


def validate_inputs(objects, subtypes, mapping, memberships):
    if objects.islet_id.isna().any() or not objects.islet_id.is_unique:
        raise ValueError("Object IDs are missing or duplicated")
    if objects.case_id.astype(str).eq("78").any():
        raise ValueError("Excluded donor present")
    if not set(objects.object_class).issubset(CLASSES):
        raise ValueError("Unexpected physical object class")
    if not objects.donor_status.isin(GROUPS).all():
        raise ValueError("Unknown disease group")
    if not objects.size_bin.astype(str).isin(SIZES).all():
        raise ValueError("Unknown geometric size bin")
    diameter = np.sqrt(4*objects.core_area_um2/np.pi)
    if not np.allclose(diameter, objects.equivalent_diameter_um, atol=1e-9):
        raise ValueError("Saved equivalent core diameter is inconsistent")
    computed = pd.cut(diameter,[0,50,100,np.inf],right=False,labels=SIZES).astype(str)
    if not computed.eq(objects.size_bin.astype(str)).all():
        raise ValueError("Saved size bin is inconsistent")
    leaves = mapping[mapping.mutually_exclusive_leaf.eq(True)].sort_values("plot_order")
    if not leaves.subtype_id.is_unique or len(leaves) != 7:
        raise ValueError("This source-bound figure expects its declared seven exclusive immune leaves")
    labels = [json.loads(r.raw_labels) for r in leaves.itertuples()]
    flattened = [label for group in labels for label in group]
    if len(flattened) != len(set(flattened)):
        raise ValueError("Immune leaf source labels overlap")
    leaf = subtypes[subtypes.subtype_id.isin(leaves.subtype_id)].copy()
    if leaf.duplicated(["islet_id","subtype_id"]).any() or len(leaf) != len(objects)*len(leaves):
        raise ValueError("Incomplete or duplicated object × immune leaf grid")
    for region in ["core","peri","field20_100"]:
        totals = leaf.groupby("islet_id")["n_immune_"+region].sum().reindex(objects.islet_id)
        if not np.array_equal(totals.to_numpy(),objects["n_immune_"+region].to_numpy()):
            raise ValueError(f"Immune leaves do not sum to broad {region} count")
    if memberships.duplicated(["case_id","islet_id","compartment","object_id"]).any():
        raise ValueError("Repeated cell within one focal object and compartment")
    if not memberships.compartment.isin(["core","peri"]).all():
        raise ValueError("Unexpected local membership compartment")
    if memberships.groupby(["case_id","object_id"]).phenotype.nunique(dropna=False).gt(1).any():
        raise ValueError("A repeated physical cell has conflicting immune identity")
    values = pd.to_numeric(memberships.Ki67_pos,errors="coerce")
    if (memberships.Ki67_pos.notna() & values.isna()).any() or not values.dropna().isin([0,1]).all():
        raise ValueError("Ki67 must retain source binary or missing values")
    if memberships.assign(Ki67_pos=values).groupby(["case_id","object_id"]).Ki67_pos.nunique(dropna=False).gt(1).any():
        raise ValueError("A repeated physical cell has conflicting source Ki67 state")
    raw_to_type={label:row.subtype_id for row in leaves.itertuples() for label in json.loads(row.raw_labels)}
    observed=memberships.assign(subtype_id=memberships.phenotype.map(raw_to_type))
    index=pd.MultiIndex.from_frame(leaf[["islet_id","subtype_id"]])
    for compartment in ["core","peri"]:
        counts=observed[observed.compartment.eq(compartment)&observed.subtype_id.notna()].groupby(["islet_id","subtype_id"]).size().reindex(index,fill_value=0)
        if not np.array_equal(counts.to_numpy(),leaf["n_immune_"+compartment].to_numpy()):
            raise ValueError(f"Persistent-ID memberships disagree with {compartment} leaf counts")
    return leaves, leaf


def donor_type_tables(objects, leaf, leaves):
    donor_info = objects[["case_id","donor_status"]].drop_duplicates().sort_values("case_id")
    rows=[]
    for cl in CLASSES:
        for size in SIZES:
            for info in donor_info.itertuples(index=False):
                obj=objects[objects.core_complete & objects.object_class.eq(cl) & objects.size_bin.astype(str).eq(size) & objects.case_id.eq(info.case_id)]
                area=float(obj.core_area_um2.sum())
                broad=int(obj.n_immune_core.sum())
                for phenotype in leaves.itertuples(index=False):
                    part=leaf[leaf.islet_id.isin(obj.islet_id) & leaf.subtype_id.eq(phenotype.subtype_id)]
                    count=int(part.n_immune_core.sum())
                    rows.append({"case_id":info.case_id,"donor_status":info.donor_status,"object_class":cl,"size_bin":size,"subtype_id":phenotype.subtype_id,"subtype_label":phenotype.subtype_label,"n_objects":len(obj),"core_area_um2":area,"broad_core_immune_cells":broad,"subtype_core_cells":count,"core_immune_composition":count/broad if broad>0 else np.nan,"core_density_cells_mm2":count*1e6/area if area>0 else np.nan,"broad_core_density_cells_mm2":broad*1e6/area if area>0 else np.nan})
    donors=pd.DataFrame(rows)
    grouped=[]
    for key,part in donors.groupby(["object_class","size_bin","donor_status","subtype_id","subtype_label"],observed=True,sort=False):
        grouped.append({**dict(zip(["object_class","size_bin","donor_status","subtype_id","subtype_label"],key)),"cohort_donors":part.case_id.nunique(),"donors_with_objects":int(part.n_objects.gt(0).sum()),"donors_with_core_immune":int(part.broad_core_immune_cells.gt(0).sum()),"objects":int(part.n_objects.sum()),"subtype_core_cells":int(part.subtype_core_cells.sum()),"broad_core_immune_cells":int(part.broad_core_immune_cells.sum()),"equal_donor_mean_core_immune_composition":part.core_immune_composition.mean(),"equal_donor_mean_core_density_cells_mm2":part.core_density_cells_mm2.mean(),"equal_donor_mean_broad_core_density_cells_mm2":part.broad_core_density_cells_mm2.mean()})
    group=pd.DataFrame(grouped)
    for key,part in group.groupby(["object_class","size_bin","donor_status"],observed=True):
        if part.donors_with_core_immune.iloc[0]>0:
            if not np.isclose(part.equal_donor_mean_core_immune_composition.sum(),1,atol=1e-12):
                raise ValueError("Donor-balanced immune composition does not sum to one")
        if part.donors_with_objects.iloc[0]>0:
            if not np.isclose(part.equal_donor_mean_core_density_cells_mm2.sum(),part.equal_donor_mean_broad_core_density_cells_mm2.iloc[0],atol=1e-10):
                raise ValueError("Donor-balanced subtype densities do not add to broad density")
    return donors,group


def render_type_figures(donors, group, leaves, out):
    colors=dict(zip(leaves.subtype_id,COLOR_LIST))
    ids=leaves.subtype_id.tolist()
    for cl in CLASSES:
        fig,axes=plt.subplots(2,3,figsize=(14,8.2),sharey="row")
        broad=donors[donors.object_class.eq(cl)].drop_duplicates(["case_id","size_bin"])
        finite=broad.broad_core_density_cells_mm2.dropna()
        upper=max(1.,float(finite.max())*1.12) if len(finite) else 1.
        for j,size in enumerate(SIZES):
            part=group[group.object_class.eq(cl)&group.size_bin.eq(size)]
            if part.objects.sum()==0:
                for ax in axes[:,j]:
                    ax.set_facecolor("#f4f5f6");ax.text(.5,.5,"No objects",transform=ax.transAxes,ha="center",va="center",color="#7c878e",fontsize=13)
                    ax.set_xticks(range(3),GROUPS)
                axes[0,j].set_title(pretty_size(size),fontsize=13)
                continue
            for i,status in enumerate(GROUPS):
                a=part[part.donor_status.eq(status)].set_index("subtype_id").reindex(ids)
                info=a.iloc[0]
                bottom=0.
                for identity in ids:
                    value=a.loc[identity,"equal_donor_mean_core_immune_composition"]
                    if pd.notna(value):
                        axes[0,j].bar(i,100*value,bottom=100*bottom,width=.62,color=colors[identity],edgecolor="white",linewidth=.45)
                        bottom+=value
                axes[0,j].text(i,103,f"{int(info.donors_with_core_immune)}/{int(info.donors_with_objects)} donors",ha="center",fontsize=9,color="#425466")
                bottom=0.
                for identity in ids:
                    value=a.loc[identity,"equal_donor_mean_core_density_cells_mm2"]
                    if pd.notna(value):
                        axes[1,j].bar(i,value,bottom=bottom,width=.62,color=colors[identity],edgecolor="white",linewidth=.45)
                        bottom+=value
                values=broad[broad.size_bin.eq(size)&broad.donor_status.eq(status)].broad_core_density_cells_mm2.dropna().to_numpy()
                offsets=np.linspace(-.13,.13,len(values)) if len(values)>1 else np.zeros(len(values))
                axes[1,j].scatter(i+offsets,values,s=30,facecolor="white",edgecolor="#263C4A",lw=1,zorder=4)
                axes[1,j].text(i,-.20,f"{int(info.objects):,} objects",transform=axes[1,j].get_xaxis_transform(),ha="center",fontsize=8,color="#425466")
            axes[0,j].set_title(pretty_size(size),fontsize=13)
            for ax in axes[:,j]:ax.set_xticks(range(3),GROUPS)
        for j in range(3):
            axes[0,j].set_ylim(0,112)
            axes[0,j].set_yticks([0,25,50,75,100])
            axes[1,j].set_ylim(0,upper)
        axes[0,0].set_ylabel("Mean donor immune\ncomposition (%)",fontsize=10)
        axes[1,0].set_ylabel("Core immune density\n(cells/mm²)",fontsize=10)
        fig.suptitle(f"{CLASS_TEXT[cl]}: core immune identities by geometric size",fontsize=15,y=.99)
        fig.legend(handles=[Patch(facecolor=colors[r.subtype_id],label=r.subtype_label) for r in leaves.itertuples()],loc="upper center",bbox_to_anchor=(.5,.94),ncol=4,frameon=False,fontsize=9)
        fig.tight_layout(rect=[0,.14,1,.84],h_pad=2.7)
        fig.text(.5,.025,"Core-complete objects, including Beta-present and Beta-absent objects. Top labels: donors with core immune cells / donors with objects.\nDensity includes zero-event donors with observed core area; hollow dots are individual donor total densities. Empty size bins remain undefined.",ha="center",fontsize=9,color="#425466",linespacing=1.5)
        legend=f"{CLASS_TEXT[cl]}, three equivalent-circle core-diameter strata (<50,50–<100,≥100 µm). Only core_complete objects enter; all Beta-presence states remain. Each donor's subtype core cell count is divided by its broad core immune cell count for composition, or by its summed core area for density. Displayed bars are arithmetic means across donors. Composition is undefined when the donor/size population has no core immune cells. Density is zero for zero events only when that donor has observed core objects and area; donors without objects have undefined density. The seven exclusive identity leaves sum to broad immune counts; broad and pooled-macrophage rollups are not additional stacked categories. Hollow dots show each donor's total core immune density. Top labels report composition-supported donors / donors with objects; bottom labels report sampled objects. Physical Islets and EndocrineClusters are separate. Saved size, count and image-edge eligibility fields are used without refitting, retyping or thresholding. No inferential tests, biological interpretation or Prism exports. Source is the selected public-app scientific input; the rebuilt v22 candidate is not used."
        save(fig,out/f"immune_types_size_{cl.lower()}",legend)


def ki67_tables(objects,memberships,leaves):
    columns=["islet_id","donor_status","object_class","size_bin","core_complete","neighborhood_complete_20_corrected"]
    m=memberships.merge(objects[columns],on="islet_id",how="left",validate="many_to_one")
    if m.core_complete.isna().any():raise ValueError("Membership has no geometry/eligibility object")
    raw_to_type={label:row.subtype_id for row in leaves.itertuples() for label in json.loads(row.raw_labels)}
    m["subtype_id"]=m.phenotype.map(raw_to_type)
    m=m[m.core_complete & m.subtype_id.notna() & (m.compartment.eq("core") | m.neighborhood_complete_20_corrected)].copy()
    before=len(m)
    # This is a size/compartment pool, not a sum of focal-object memberships.
    keys=["case_id","object_class","size_bin","compartment","object_id"]
    m=m.drop_duplicates(keys)
    m["Ki67_pos"]=pd.to_numeric(m.Ki67_pos,errors="raise").astype("Int8")
    donor_info=objects[["case_id","donor_status"]].drop_duplicates()
    rows=[]
    for cl in CLASSES:
        for size in SIZES:
            for compartment in ["core","peri"]:
                for donor in donor_info.itertuples(index=False):
                    pool=m[m.object_class.eq(cl)&m.size_bin.astype(str).eq(size)&m.compartment.eq(compartment)&m.case_id.eq(donor.case_id)]
                    for identity in leaves.itertuples(index=False):
                        cells=pool[pool.subtype_id.eq(identity.subtype_id)]
                        measured=cells.Ki67_pos.dropna()
                        positive=int(measured.eq(1).sum())
                        rows.append({"case_id":donor.case_id,"donor_status":donor.donor_status,"object_class":cl,"size_bin":size,"compartment":compartment,"subtype_id":identity.subtype_id,"subtype_label":identity.subtype_label,"unique_cells":len(cells),"callable_cells":len(measured),"positive_cells":positive,"negative_cells":len(measured)-positive,"uncallable_cells":int(cells.Ki67_pos.isna().sum()),"fraction_positive_callable":positive/len(measured) if len(measured) else np.nan})
    donor=pd.DataFrame(rows)
    group=donor.groupby(["object_class","size_bin","compartment","donor_status","subtype_id","subtype_label"],observed=True,sort=False).agg(donors_with_callable_cells=("fraction_positive_callable","count"),equal_donor_mean_positive_fraction=("fraction_positive_callable","mean"),unique_cells=("unique_cells","sum"),callable_cells=("callable_cells","sum"),positive_cells=("positive_cells","sum"),uncallable_cells=("uncallable_cells","sum")).reset_index()
    return donor,group,{"eligible_memberships_before_deduplication":before,"unique_within_donor_class_size_compartment":len(m),"deduplication_keys":keys,"core_eligibility":"core_complete","peri_eligibility":"core_complete AND neighborhood_complete_20_corrected","state":"Source Ki67_pos; no rethresholding; only callable cells enter positivity denominator"}


def render_ki67(group,leaves,out):
    columns=[(compartment,status,size) for compartment in ["core","peri"] for status in GROUPS for size in SIZES]
    for cl in CLASSES:
        table=group[group.object_class.eq(cl)].set_index(["subtype_id","compartment","donor_status","size_bin"])
        values=np.full((len(leaves),len(columns)),np.nan)
        fig,ax=plt.subplots(figsize=(17.5,6.3))
        cmap=plt.get_cmap("YlGnBu").copy();cmap.set_bad("#D9DFE2")
        for i,identity in enumerate(leaves.itertuples(index=False)):
            for j,(compartment,status,size) in enumerate(columns):
                row=table.loc[(identity.subtype_id,compartment,status,size)]
                if row.donors_with_callable_cells:
                    values[i,j]=100*row.equal_donor_mean_positive_fraction
        vmax=100.
        im=ax.imshow(values,cmap=cmap,vmin=0,vmax=vmax,aspect="auto")
        for i,identity in enumerate(leaves.itertuples(index=False)):
            for j,(compartment,status,size) in enumerate(columns):
                row=table.loc[(identity.subtype_id,compartment,status,size)]
                color="white" if pd.notna(values[i,j]) and values[i,j]>.60*vmax else "#203B4A"
                label=f"{values[i,j]:.1f}%\nn={int(row.donors_with_callable_cells)}\nc={int(row.callable_cells):,}" if np.isfinite(values[i,j]) else "Unobserved"
                ax.text(j,i,label,ha="center",va="center",fontsize=7.1,color=color)
        ax.set_yticks(range(len(leaves)),leaves.subtype_label.tolist(),fontsize=9)
        ax.set_xticks(range(len(columns)),[pretty_size(size).replace(" µm","") for c,g,size in columns],fontsize=8)
        ax.tick_params(length=0)
        ax.set_xticks(np.arange(-.5,len(columns),1),minor=True);ax.set_yticks(np.arange(-.5,len(leaves),1),minor=True)
        ax.grid(which="minor",color="white",linewidth=.8);ax.tick_params(which="minor",length=0)
        for boundary in [2.5,5.5,8.5,11.5,14.5]:ax.axvline(boundary,color="#81939E",lw=1.6 if boundary!=8.5 else 3)
        for j,(compartment,status,size) in enumerate(columns):
            if size==SIZES[1]:
                ax.text(j,-.94,status,ha="center",va="center",fontsize=10,fontweight="bold")
        ax.text(4,-1.53,"Core",ha="center",fontsize=12,fontweight="bold")
        ax.text(13,-1.53,"Peri (complete 20 µm neighborhood)",ha="center",fontsize=12,fontweight="bold")
        ax.set_xlabel("Equivalent core diameter (µm)",labelpad=12)
        fig.suptitle(f"{CLASS_TEXT[cl]}: source binary nuclear Ki67 by immune identity and size",fontsize=14,y=.98)
        fig.colorbar(im,ax=ax,fraction=.018,pad=.02,label="Mean donor positive fraction (%)")
        fig.subplots_adjust(left=.15,right=.94,top=.79,bottom=.23)
        fig.text(.5,.055,"Cell values are equal-donor means. n = donors with callable cells; c = total callable unique cells. Gray = no observed callable population.\nSource binary state calls are retained. Cell IDs are deduplicated within donor × physical class × size × compartment; pools can overlap across size bins.\nCore uses core-complete objects; peri additionally requires a complete 20 µm neighborhood. All Beta-presence states remain. No inferential tests.",ha="center",fontsize=8.5,color="#425466",linespacing=1.5)
        legend=f"{CLASS_TEXT[cl]}; source binary Ki67 measured within each of seven mutually exclusive curated immune leaves, stratified by geometric core size and disease group. Each cell's source binary value is retained; only nonmissing0/1 values enter its measured denominator. First deduplicate persistent cells within donor×physicalclass×size×compartment so repeated peri memberships do not inflate the pool; a cell can remain in pools for distinct size bins, and that is documented. Core pools require core_complete; peri pools additionally require neighborhood_complete_20_corrected. These source populations therefore differ where a core is intact but its peri acquisition support is incomplete. Compute positive/callable within each donor, then show arithmetic donor means. Each heatmap number gives percentage; n is donors with a nonzero callable denominator, c sums their unique callable cells. Unobserved populations are gray rather than false zero. Both physical-class figures use the same0–100percent color scale. All Beta-presence states are included. The selected source is the current public-app scientific input, not rebuilt v22. No inference, biological interpretation, new marker thresholds or Prism exports."
        save(fig,out/f"ki67_size_identity_{cl.lower()}",legend)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input-root",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--rerender",action="store_true",help="Replace only this script's output after proving all input hashes unchanged")
    args=parser.parse_args()
    source=args.input_root.resolve();out=args.output.resolve()
    if out==source or source in out.parents:
        raise ValueError("Choose an output directory outside input root")
    inputs={name:source/name for name in ["objects.parquet","subtypes.parquet","memberships.parquet","subtype_mapping.csv","input_protocol.json","source_audits.json"]}
    if out.exists() and any(out.iterdir()):
        previous=out/"source_figure_audit.json"
        if not args.rerender or not previous.is_file():
            raise ValueError("Choose a fresh output directory; --rerender requires this script's previous input proof")
        proof=json.loads(previous.read_text())
        if proof.get("input_root")!=str(source) or proof.get("input_sha256")!={str(p):sha(p) for p in inputs.values()}:
            raise ValueError("Rerendering requires exactly unchanged bound input files")
    protocol=json.loads(inputs["input_protocol.json"].read_text())
    if not protocol.get("source_selection",{}).get("authorized_for_analysis"):
        raise ValueError("Input protocol does not identify an authorized source")
    if protocol["source_selection"].get("unreviewed_v22_used",True):
        raise ValueError("This requested overview must use the selected accepted public-app inputs")
    objects=pd.read_parquet(inputs["objects.parquet"])
    subtypes=pd.read_parquet(inputs["subtypes.parquet"])
    mapping=pd.read_csv(inputs["subtype_mapping.csv"])
    memberships=pd.read_parquet(inputs["memberships.parquet"])
    leaves,leaf=validate_inputs(objects,subtypes,mapping,memberships)
    donors,group=donor_type_tables(objects,leaf,leaves)
    ki_donor,ki_group,ki_audit=ki67_tables(objects,memberships,leaves)
    out.mkdir(parents=True,exist_ok=True)
    donors.to_csv(out/"donor_type_size_composition_density.csv",index=False)
    group.to_csv(out/"type_size_group_plotdata.csv",index=False)
    ki_donor.to_csv(out/"ki67_donor_type_size_compartment.csv",index=False)
    ki_group.to_csv(out/"ki67_group_plotdata.csv",index=False)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.fonttype":"none","axes.spines.top":False,"axes.spines.right":False})
    render_type_figures(donors,group,leaves,out)
    render_ki67(ki_group,leaves,out)
    cohort=objects.groupby(["object_class","size_bin"],observed=True).agg(source_objects=("islet_id","size"),core_complete_objects=("core_complete","sum"))
    cohort=cohort.reindex(pd.MultiIndex.from_product([CLASSES,SIZES],names=["object_class","size_bin"]),fill_value=0).reset_index()
    cohort.to_csv(out/"physical_class_size_inventory.csv",index=False)
    audit={"date":"2026-11-18","input_root":str(source),"source_selection":protocol["source_selection"],"exclusive_leaves":leaves.to_dict("records"),"all_leaf_counts_sum_to_broad":True,"persistent_ID_memberships_match_every_core_peri_leaf_count":True,"donor_composition_and_density_additivity":True,"deduplication_and_state_coverage":ki_audit,"object_inventory":cohort.to_dict("records"),"only_core_complete_objects":True,"all_beta_presence_states":True,"new_inferential_tests":0,"new_thresholds":0,"Prism_exports":0,"input_sha256":{str(p):sha(p) for p in inputs.values()},"script_sha256":sha(Path(__file__).resolve()),"output_sha256":{str(p):sha(p) for p in out.glob("*") if p.is_file() and p.name not in {"source_figure_audit.json","visual_review.json"}}}
    (out/"source_figure_audit.json").write_text(json.dumps(audit,indent=2)+"\n")
    print(json.dumps({"figures":len(list(out.glob("*.png"))),"donor_type_size_rows":len(donors),"Ki67_donor_rows":len(ki_donor),"source_selection":protocol["source_selection"]["selection"],"inventory":cohort.to_dict("records")},indent=2))


if __name__=="__main__":main()
