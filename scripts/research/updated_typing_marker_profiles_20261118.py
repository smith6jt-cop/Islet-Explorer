#!/usr/bin/env python3
"""All immune-associated marker profiles using bound, existing marker calls.

Descriptive only. No new threshold, quantitative INS endpoint, identity change,
or hypothesis fit. Unique IDs connect current cells to current object geometry.
"""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

MARKERS=["CD45","CD3e","CD8a","CD4","CD20","CD68","CD163","HLADR","CD35","LGALS3","CD44","VIM"]
GROUPS=["ND","Aab+","T1D"]
SIZES=["<50 um","50-<100 um",">=100 um"]


def sha(p):
    with Path(p).open("rb") as stream:return hashlib.file_digest(stream,"sha256").hexdigest()


def summarize(inputs,source,out):
    manifest=json.loads((source/"manifest.json").read_text())
    if manifest.get("status")!="passed":raise ValueError("Marker source has not passed parity checks")
    protocol=json.loads((inputs/"input_protocol.json").read_text())
    if not protocol["source_selection"]["authorized_for_analysis"]:raise ValueError("Unbound analysis")
    if Path(manifest["canonical_root"]).resolve()!=Path(protocol["app_root"]).resolve():
        raise ValueError("Marker source and recounted inputs belong to different generations")
    cells=pd.read_parquet(inputs/"memberships.parquet")
    objects=pd.read_parquet(inputs/"objects.parquet")
    immune=set(json.loads(x)[0] for x in pd.read_csv(inputs/"subtype_mapping.csv").query("mutually_exclusive_leaf == True").raw_labels)
    cells=cells[cells.phenotype.isin(immune)].copy()
    cells=cells.merge(objects[["islet_id","donor_status","object_class","size_bin","core_complete","neighborhood_complete_20_corrected"]],on="islet_id",how="left",validate="many_to_one")
    cells=cells[cells.core_complete & (cells.compartment.eq("core") | cells.neighborhood_complete_20_corrected)].copy()
    if cells.donor_status.isna().any():raise ValueError("Missing object metadata")
    cols=["object_id","phenotype",*[prefix+marker for marker in MARKERS for prefix in ["pos__","measured__","scaled__"]]]
    rows=[];bindings=[]
    for case,z in cells.groupby("case_id",sort=True):
        case=str(case)
        path=source/"by_case"/f"{case}.parquet"
        marker=pd.read_parquet(path,columns=cols)
        if marker.object_id.duplicated().any():raise ValueError("Nonunique marker cell IDs")
        z=z.merge(marker,on="object_id",how="left",validate="many_to_one",suffixes=("","_marker"))
        if not z.phenotype.eq(z.phenotype_marker).all():raise ValueError("Marker source uses different typing")
        keys=["case_id","donor_status","object_class","size_bin","compartment"]
        for key,part in z.groupby(keys,observed=True):
            # Overlapping peri memberships are not counted repeatedly within a
            # donor/class/size/compartment marker profile.
            part=part.drop_duplicates("object_id")
            for marker_name in MARKERS:
                measured=part["measured__"+marker_name]
                if measured.isna().any():raise ValueError("Missing marker source record")
                values=part["pos__"+marker_name]
                usable=measured.eq(True)&values.notna()
                if not values[usable].isin([0,1]).all():raise ValueError("Nonbinary accepted marker flag")
                n=int(usable.sum())
                rows.append({**dict(zip(keys,key)),"marker":marker_name,"immune_cells":len(part),"measured_cells":int(measured.sum()),"binary_calls_with_measurement":n,
                             "positive_cells":int(values[usable].sum()),"positive_proportion":float(values[usable].mean()) if n else np.nan,
                             "scaled_mean_measured":float(part.loc[measured.eq(True),"scaled__"+marker_name].mean()) if measured.any() else np.nan})
        bindings.append({"case_id":case,"marker_source_sha256":sha(path),"joined_object_memberships":len(z)})
    donor=pd.DataFrame(rows)
    donor.to_csv(out/"donor_size_marker_profiles.csv",index=False)
    balanced=donor.groupby(["donor_status","object_class","size_bin","compartment","marker"],observed=True).agg(positive_proportion=("positive_proportion","mean"),donors_with_measured_calls=("positive_proportion","count"),unique_cells_within_donor_strata=("immune_cells","sum"),measured_calls=("binary_calls_with_measurement","sum"),positive_calls=("positive_cells","sum"),mean_scaled_measured=("scaled_mean_measured","mean")).reset_index()
    balanced.to_csv(out/"equal_donor_size_marker_profiles.csv",index=False)
    (out/"source_bindings.json").write_text(json.dumps({"source_selection":protocol["source_selection"],"source_marker_manifest_sha256":sha(source/"manifest.json"),"inputs_membership_sha256":sha(inputs/"memberships.parquet"),"donor_sources":bindings,"markers":MARKERS,"unique_within":"donor x object class x size x compartment; a peri cell can appear in different bins/classes","marker_calls":"Existing per-image accepted typing/display levels, no common0.10 rethreshold","quantitative_INS_endpoints":0,"hypothesis_tests":0,"Prism_exports":0},indent=2)+"\n")
    return balanced


def figures(d,out):
    cmap=plt.get_cmap("YlGnBu").copy();cmap.set_bad("#d9dfe3")
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10,"svg.fonttype":"none"})
    for kind,label in [("Islet","Physical islets"),("EndocrineCluster","Endocrine clusters")]:
        fig,axes=plt.subplots(1,2,figsize=(15,8),sharey=True)
        for ax,comp in zip(axes,["core","peri"]):
            z=d[(d.object_class==kind)&(d.compartment==comp)].set_index(["marker","donor_status","size_bin"])
            matrix=np.full((len(MARKERS),9),np.nan)
            for i,marker in enumerate(MARKERS):
                for j,(group,size) in enumerate((g,s) for g in GROUPS for s in SIZES):
                    key=(marker,group,size)
                    if key not in z.index:continue
                    row=z.loc[key]
                    if not row.donors_with_measured_calls:continue
                    matrix[i,j]=100*row.positive_proportion
            image=ax.imshow(np.ma.masked_invalid(matrix),aspect="auto",vmin=0,vmax=100,cmap=cmap)
            for i in range(len(MARKERS)):
                for j,(group,size) in enumerate((g,s) for g in GROUPS for s in SIZES):
                    if not np.isfinite(matrix[i,j]):continue
                    n=int(z.loc[(MARKERS[i],group,size),"donors_with_measured_calls"])
                    ax.text(j,i,f"{matrix[i,j]:.0f}%\nn={n}",ha="center",va="center",fontsize=8,color="white" if matrix[i,j]>55 else "#213c4a")
            ax.set_xticks(range(9),[s.replace(" um","").replace(">=","≥") for g in GROUPS for s in SIZES],rotation=40,ha="right")
            ax.set_yticks(range(len(MARKERS)),MARKERS)
            ax.set_title("Core" if comp=="core" else "Surrounding 20 µm",fontsize=12,pad=25)
            for j,group in enumerate(GROUPS):ax.text(j*3+1,-.75,group,ha="center",fontsize=11)
            for boundary in [2.5,5.5]:ax.axvline(boundary,color="white",lw=2)
            ax.tick_params(length=0)
            ax.set_xlabel("Equivalent core diameter (µm)")
        fig.suptitle(f"{label}: immune-marker profiles by size",fontsize=16,y=.98)
        fig.colorbar(image,ax=list(axes),label="Marker-positive among measured curated immune cells (%)",fraction=.025,pad=.025)
        fig.text(.08,.035,"Equal-donor means; n = donors with measured calls. Gray = no measured population. Core completeness is required; peri also requires complete 20-µm support.\nMarker-positive populations overlap and do not redefine identity. Existing per-image typing/display thresholds are retained; no new threshold or hypothesis test.",fontsize=9,color="#425466",linespacing=1.5)
        fig.subplots_adjust(left=.08,right=.87,bottom=.19,top=.84,wspace=.15)
        stem="islet_immune_marker_profiles" if kind=="Islet" else "cluster_immune_marker_profiles"
        for ext in ["png","svg"]:fig.savefig(out/f"{stem}.{ext}",dpi=180,facecolor="white")
        plt.close(fig)
        (out/f"{stem}_legend.txt").write_text(f"{label}. Each cell is a donor-balanced mean marker-positive proportion among measured curated immune cells, using existing accepted per-image whole-cell/nuclear/display calibration. Source IDs link current typing to marker calls; shared peri IDs are deduplicated within donor/class/size/compartment. Core-complete objects contribute to core; complete20µm support is additionally required for peri. All cells, donor counts and assay availability are in the tables. Gray does not mean zero. Raw source flag0 on an unmeasured marker is retained in source tables but excluded from measured profile denominators. No inferential comparisons or quantitative INS endpoint. Source: accepted current public-app Gal3 update,3,199,606canonical cells; newly rebuiltv22 is not used.\n")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs",type=Path,required=True)
    p.add_argument("--marker-source",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    if a.output.exists():raise FileExistsError("Use fresh profile output")
    a.output.mkdir(parents=True)
    d=summarize(a.inputs,a.marker_source,a.output)
    figures(d,a.output)
    print(json.dumps({"markers":len(MARKERS),"donor_profile_rows":len(d),"hypothesis_tests":0},indent=2))


if __name__=="__main__":main()
