#!/usr/bin/env python3
"""Source-bound cohort/type/state overview, with no inferential tests or default data root.

The caller must select an accepted source. This script never changes source
typing, thresholds, geometry, or the app. It reads unique canonical cells rather
than summing repeated object/peri memberships. No candidate is run implicitly.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("MPLCONFIGDIR", "/tmp/islet-updated-typing-overview-mpl")
import numpy as np
import pandas as pd
import pyarrow.parquet as pq
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts"))
sys.path.insert(0, str(ROOT / "scripts/uniform/typing"))
from excluded_donors import assert_no_excluded, canonical_id  # noqa: E402
from codex_typing import LEGACY_MACROPHAGE_LABELS  # noqa: E402

GROUPS = ["ND", "Aab+", "T1D"]
STATUS_COLORS = {"ND": "#3778a8", "Aab+": "#c26736", "T1D": "#34854f"}
STATE_CANDIDATES = ["Ki67_pos", "CD44_pos", "NaKATPase_pos", "BActin_pos", "KRT14_pos"]
BROAD_ORDER = ["Endocrine", "Immune", "Acinar", "Ductal", "Other exocrine", "Stromal", "Blood-vessel endothelium", "Lymphatic endothelium", "Neural", "Unresolved / conflict"]
BROAD_COLORS = dict(zip(BROAD_ORDER, ["#8D6E63", "#283593", "#00ACC1", "#009688", "#80CBC4", "#A6A000", "#FF7043", "#F6B26B", "#AB47BC", "#BDBDBD"]))
IMMUNE_ORDER = ["Hematopoietic CD45+", "T cell", "CD8a Tcell", "CD4 Tcell", "B cell", "Macrophage_LGALS3+", "Macrophage_LGALS3-", "Macrophage"]
IMMUNE_COLORS = ["#999999", "#56B4E9", "#0072B2", "#CC79A7", "#E69F00", "#009E73", "#80BFA5", "#47765F"]


def sha(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def normalize_label(label: str) -> str:
    return LEGACY_MACROPHAGE_LABELS.get(label, label)


def binary_state(series: pd.Series, name: str) -> pd.Series:
    """Boolean, numeric 0/1 and missing values only; unknown never becomes zero."""
    values = pd.to_numeric(series, errors="coerce")
    if (series.notna() & values.isna()).any() or not values.dropna().isin([0, 1]).all():
        raise ValueError(f"{name} has a nonbinary measured value")
    return values.astype("Int8")


def broad_label(label: str, groups: dict[str, list[str]]) -> str:
    if label in groups["endocrine"]:
        return "Endocrine"
    if label in groups["immune"]:
        return "Immune"
    if label in {"Acinar", "Exocrine Acinar"} or label.startswith("Exocrine Acinar "):
        return "Acinar"
    if label in {"Ductal", "Exocrine Ductal"} or label.startswith(("Exocrine Ductal ", "Ductal ")):
        return "Ductal"
    if label == "Exocrine" or label.startswith("Exocrine "):
        return "Other exocrine"
    if label in {"Stromal", "Fibroblast pattern"} or label.startswith("Fibroblast "):
        return "Stromal"
    if label == "Endothelium Blood Vessel":
        return "Blood-vessel endothelium"
    if label == "Endothelium Lymphatic":
        return "Lymphatic endothelium"
    if label == "Neural":
        return "Neural"
    return "Unresolved / conflict"


def registry(manifest: dict) -> tuple[pd.DataFrame, dict]:
    labels = manifest.get("labels")
    groups = manifest.get("label_groups")
    if not isinstance(labels, list) or not groups or not {"endocrine", "immune"}.issubset(groups):
        raise ValueError("Source uniform_release.json lacks the identity/group contract")
    normalized_groups = {k: sorted({normalize_label(x) for x in values}) for k, values in groups.items()}
    if set(normalized_groups["endocrine"]) & set(normalized_groups["immune"]):
        raise ValueError("Endocrine and immune leaf groups overlap")
    rows = [{"raw_phenotype": label, "identity_leaf": normalize_label(label), "broad_category": broad_label(normalize_label(label), normalized_groups)} for label in labels]
    mapping = pd.DataFrame(rows)
    if not mapping.raw_phenotype.is_unique:
        raise ValueError("Source label registry contains duplicate raw identities")
    unrecognized_mac = mapping[mapping.identity_leaf.str.contains("Macrophage", regex=False) & ~mapping.identity_leaf.isin(["Macrophage", "Macrophage_LGALS3+", "Macrophage_LGALS3-"])]
    if len(unrecognized_mac):
        raise ValueError(f"Unknown macrophage labels need an explicit mapping: {unrecognized_mac.raw_phenotype.tolist()}")
    return mapping, normalized_groups


def prepare_cells(cells: pd.DataFrame, case: str, mapping: pd.DataFrame, states: list[str], edge: pd.DataFrame | None = None) -> tuple[pd.DataFrame, dict]:
    required = {"object_id", "phenotype"}
    if not required.issubset(cells):
        raise ValueError(f"Cell table missing {required-set(cells)}")
    if cells.object_id.isna().any() or not cells.object_id.is_unique:
        raise ValueError("Canonical physical-cell IDs must be nonmissing and unique within image/donor")
    if cells.phenotype.isna().any() or cells.phenotype.astype(str).str.strip().eq("").any():
        raise ValueError("Canonical identity must be nonempty")
    assert_no_excluded([case], "Updated typing overview")
    if "case_id" in cells and not cells.case_id.map(canonical_id).eq(case).all():
        raise ValueError("Cell case IDs differ from the source partition")
    d = cells.copy()
    d["case_id"] = case
    raw_count = len(d)
    edge_status = "unknown: source canonical cell table has no explicit acquisition-edge flag"
    if edge is not None:
        if edge.object_id.isna().any() or not edge.object_id.is_unique:
            raise ValueError("Acquisition-edge table has duplicate/missing cell IDs")
        if "edge_analysis_eligible" not in edge:
            raise ValueError("Edge table lacks edge_analysis_eligible")
        d = d.drop(columns=["edge_analysis_eligible"], errors="ignore").merge(edge[["object_id", "edge_analysis_eligible"]], on="object_id", how="left", validate="one_to_one")
        edge_status = "explicit external edge eligibility joined by persistent ID"
    if "edge_analysis_eligible" in d:
        flag = binary_state(d.edge_analysis_eligible, "edge_analysis_eligible")
        if flag.isna().any():
            raise ValueError("Edge eligibility must be known for every source cell")
        d = d[flag.eq(1)].copy()
        if edge is None:
            edge_status = "explicit canonical acquisition-edge eligibility"
    d = d.rename(columns={"phenotype": "raw_phenotype"}).merge(mapping, on="raw_phenotype", how="left", validate="many_to_one")
    if d.identity_leaf.isna().any():
        raise ValueError("Observed cell label is absent from the source registry")
    for state in states:
        d[state] = binary_state(d[state], state) if state in d else pd.Series(pd.NA, index=d.index, dtype="Int8")
    # Unknown is a state of measurement; it is never a negative call.
    tokens = [d[state].astype("string").fillna("?").radd(state + "=") for state in states]
    d["state_vector"] = tokens[0] if tokens else "no_state_measurements"
    for token in tokens[1:]:
        d["state_vector"] = d.state_vector.str.cat(token, sep=";")
    d["detailed_category"] = d.identity_leaf.str.cat(d.state_vector, sep=" | ")
    if d.duplicated(["case_id", "object_id"]).any():
        raise ValueError("A physical cell entered multiple detailed categories")
    return d, {"case_id": case, "source_cells": raw_count, "included_cells": len(d), "edge_excluded_cells": raw_count-len(d), "acquisition_edge_status": edge_status}


def complete_counts(d: pd.DataFrame, donors: pd.DataFrame, category: str, categories: list[str]) -> pd.DataFrame:
    observed = d.groupby(["case_id", category], observed=True).size().rename("cells").reset_index()
    grid = pd.MultiIndex.from_product([donors.case_id, categories], names=["case_id", category]).to_frame(index=False)
    out = grid.merge(observed, on=["case_id", category], how="left", validate="one_to_one")
    out["cells"] = out.cells.fillna(0).astype(int)  # Absent cell populations, not missing assays.
    out = out.merge(donors[["case_id", "donor_status", "included_cells"]], on="case_id", validate="many_to_one")
    out["proportion"] = out.cells.div(out.included_cells.where(out.included_cells > 0))
    return out


def summarize_state(d: pd.DataFrame, donors: pd.DataFrame, categories: list[str], states: list[str]) -> pd.DataFrame:
    rows = []
    for info in donors.itertuples(index=False):
        donor = d[d.case_id.eq(info.case_id)]
        for label in categories:
            sub = donor if label == "ALL_CELLS" else donor[donor.identity_leaf.eq(label)]
            for state in states:
                measured = sub[state].dropna()
                positive = int(measured.eq(1).sum())
                rows.append({"case_id": info.case_id, "donor_status": info.donor_status, "identity_leaf": label, "state": state, "cells": len(sub), "callable_cells": len(measured), "uncallable_cells": int(sub[state].isna().sum()), "positive_cells": positive, "negative_cells": len(measured)-positive, "positive_fraction_callable": positive/len(measured) if len(measured) else np.nan})
    return pd.DataFrame(rows)


def disease_means(table: pd.DataFrame, category: str, value: str) -> pd.DataFrame:
    return table.groupby(["donor_status", category], observed=True, sort=False).agg(donors_with_measured_denominator=(value, "count"), equal_donor_mean_proportion=(value, "mean"), pooled_cell_count=("cells", "sum")).reset_index()


def save(fig, path: Path, legend: str):
    for ext in ["png", "svg"]:
        fig.savefig(path.with_suffix("." + ext), dpi=200, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    path.with_name(path.name + "_legend.txt").write_text(legend + "\n")


def render(donors, broad, disease, immune, state, immune_labels, output, scope):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "svg.fonttype": "none", "axes.spines.top": False, "axes.spines.right": False})
    active = [x for x in BROAD_ORDER if broad.loc[broad.broad_category.eq(x), "cells"].sum() > 0]
    fig, axes = plt.subplots(1, 2, figsize=(15, 7), gridspec_kw={"width_ratios": [3.8, 1.2]})
    for ax, indices, table, index in [(axes[0], donors.case_id.tolist(), broad, "case_id"), (axes[1], GROUPS, disease, "donor_status")]:
        value = "proportion" if index == "case_id" else "equal_donor_mean_proportion"
        wide = table.pivot(index=index, columns="broad_category", values=value).reindex(index=indices, columns=active)
        bottom = np.zeros(len(indices))
        for category in active:
            values = wide[category].to_numpy(float)*100
            ax.bar(range(len(indices)), values, bottom=bottom, color=BROAD_COLORS[category], width=.85)
            bottom += values
        ax.set(xticks=range(len(indices)), xticklabels=indices, ylim=(0, 100), ylabel="Proportion of eligible unique cells (%)")
        ax.tick_params(axis="x", rotation=90 if index == "case_id" else 0)
        ax.set_title("Individual donors" if index == "case_id" else "Equal-donor disease means", pad=34)
    for group in GROUPS:
        indices = np.flatnonzero(donors.donor_status.eq(group).to_numpy())
        if len(indices):
            axes[0].text(indices.mean(), 104, f"{group} (n={len(indices)})", ha="center", color=STATUS_COLORS[group])
    fig.suptitle(f"Current cohort and cell-type proportions · {int(donors.included_cells.sum()):,} cells / {len(donors)} donors", fontsize=15, y=.99)
    fig.legend(handles=[Patch(facecolor=BROAD_COLORS[x], label=x) for x in active], loc="lower center", ncol=5, frameon=False, fontsize=9)
    fig.tight_layout(rect=[0, .15, 1, .94])
    legend = "Each physical source cell has one canonical identity and enters one broad displayed category. Raw and normalized leaf counts are exported; conflict/unresolved cells remain in denominators. Disease bars are arithmetic means of donor proportions, including zero categories, without inferential tests. " + scope
    save(fig, output/"figures/cohort_cell_type_overview", legend)

    labels = [x for x in IMMUNE_ORDER if x in immune_labels] + sorted(set(immune_labels)-set(IMMUNE_ORDER))
    palette = {label: IMMUNE_COLORS[i % len(IMMUNE_COLORS)] for i,label in enumerate(labels)}
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.4), gridspec_kw={"width_ratios": [1.3, 2.5]})
    comp = immune.groupby(["donor_status", "identity_leaf"], observed=True).immune_fraction.mean().unstack().reindex(index=GROUPS, columns=labels)
    bottom = np.zeros(3)
    for label in labels:
        values = comp[label].to_numpy(float)*100
        axes[0].bar(range(3), values, bottom=bottom, color=palette[label], width=.65)
        bottom += values
    axes[0].set(xticks=range(3), xticklabels=GROUPS, ylim=(0,100), ylabel="Proportion of curated immune cells (%)", title="Immune identities; equal-donor means")
    display = lambda x: x.replace("Macrophage_LGALS3+", "Macrophage Gal3+").replace("Macrophage_LGALS3-", "Macrophage Gal3−")
    axes[0].legend(handles=[Patch(facecolor=palette[x], label=display(x)) for x in labels], loc="upper left", bbox_to_anchor=(0, -.20), frameon=False, ncol=2, fontsize=8)
    for i,label in enumerate(labels):
        for j,group in enumerate(GROUPS):
            part = state[state.state.eq("Ki67_pos") & state.identity_leaf.eq(label) & state.donor_status.eq(group)]
            values = part.positive_fraction_callable.dropna().to_numpy()*100
            x = i + (j-1)*.22
            if len(values):
                offsets = np.linspace(-.035,.035,len(values)) if len(values)>1 else [0]
                axes[1].scatter(x+np.asarray(offsets), values, s=17, color=STATUS_COLORS[group], alpha=.8)
                axes[1].plot([x-.08,x+.08], [np.mean(values)]*2, color=STATUS_COLORS[group], lw=2)
    measured = state.loc[state.state.eq("Ki67_pos") & state.identity_leaf.isin(labels), "positive_fraction_callable"].dropna()
    upper = min(100., max(1., float(measured.max())*125)) if len(measured) else 1.
    axes[1].set(xticks=range(len(labels)), xticklabels=[display(x) for x in labels], ylabel="Ki67-positive / callable cells (%)", title="Source binary nuclear Ki67; individual donors", ylim=(0,upper))
    axes[1].tick_params(axis="x", rotation=45)
    for tick in axes[1].get_xticklabels(): tick.set_ha("right")
    axes[1].legend(handles=[Patch(facecolor=STATUS_COLORS[x], label=x) for x in GROUPS], loc="upper right", frameon=False)
    fig.suptitle("Immune cell identities and binary Ki67 state", fontsize=15, y=.99)
    fig.tight_layout(rect=[0,.12,1,.94])
    legend = "Immune categories form an exclusive partition from the source release registry; old macrophage labels are mapped only by the checked-in legacy Gal3 map. Composition excludes a donor only if its immune denominator is zero. Ki67 points show one donor and identity with a nonzero callable denominator; missing measurements are not negative, absent populations are not plotted. Bars are arithmetic means of displayed donor values. Source binary state calls are retained without rethresholding. State attributes are not additional identity bins; the full joint identity-by-state partition is exported. No hypothesis tests, biological interpretations or Prism exports. " + scope
    save(fig, output/"figures/immune_identity_ki67_overview", legend)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--app-root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--edge-cell-dir", type=Path, help="Optional hash-bound edge eligibility partitions keyed by source object_id")
    parser.add_argument("--require-edge-flags", action="store_true")
    args = parser.parse_args()
    app = args.app_root.resolve(); output = args.output.resolve()
    if output == app or app in output.parents or (output.exists() and any(output.iterdir())):
        raise ValueError("Use a fresh nonempty-free output directory outside the source app root")
    manifest_path = app/"uniform_release.json"
    manifest = json.loads(manifest_path.read_text())
    mapping, groups = registry(manifest)
    files = sorted((app/"cell_types").glob("*.parquet"))
    if not files:
        raise ValueError("No canonical source cell partitions")
    cases = [canonical_id(p.stem) for p in files]
    if len(set(cases)) != len(cases):
        raise ValueError("Duplicate canonical donor partitions")
    assert_no_excluded(cases, "Overview source partitions")
    expected = manifest.get("donors")
    if isinstance(expected, int) and len(files) != expected:
        raise ValueError("Canonical cell partition count differs from release donor count")
    schemas = {p: pq.read_schema(p).names for p in files}
    states = [state for state in STATE_CANDIDATES if any(state in names for names in schemas.values())]
    if "Ki67_pos" not in states:
        raise ValueError("Source has no binary Ki67 state; this overview will not invent one")
    donor_source = app/"endocrine_objects_by_donor.csv"
    donor = pd.read_csv(donor_source, dtype={"case_id":str})
    donor["case_id"] = donor.case_id.map(canonical_id)
    if donor.case_id.duplicated().any() or set(donor.case_id) != set(cases) or not donor.donor_status.isin(GROUPS).all():
        raise ValueError("Source donor/status table does not exactly cover canonical cells")
    output.mkdir(parents=True, exist_ok=True)
    for folder in ["data", "figures", "data/identity_state_cells"]: (output/folder).mkdir(exist_ok=True)
    frames=[]; audits=[]; inputs={str(manifest_path):sha(manifest_path),str(donor_source):sha(donor_source), str(ROOT/"scripts/uniform/typing/codex_typing.py"):sha(ROOT/"scripts/uniform/typing/codex_typing.py")}
    for path in files:
        case=canonical_id(path.stem)
        cols=[c for c in ["object_id","case_id","phenotype","cell_region","edge_analysis_eligible",*states] if c in schemas[path]]
        cells=pd.read_parquet(path,columns=cols)
        edge=None
        if args.edge_cell_dir:
            edge_path=args.edge_cell_dir/f"{case}.parquet"
            edge=pd.read_parquet(edge_path,columns=["object_id","edge_analysis_eligible"])
            inputs[str(edge_path.resolve())]=sha(edge_path)
        d,audit=prepare_cells(cells,case,mapping,states,edge)
        if args.require_edge_flags and audit["acquisition_edge_status"].startswith("unknown"):
            raise ValueError(f"{case}: requested acquisition-edge eligibility is unavailable")
        audit["source_path"]=str(path);audit["source_sha256"]=sha(path)
        inputs[str(path)]=audit["source_sha256"]
        d.to_parquet(output/f"data/identity_state_cells/{case}.parquet",index=False)
        frames.append(d);audits.append(audit)
    cells=pd.concat(frames,ignore_index=True)
    audit=pd.DataFrame(audits)
    donor=donor.merge(audit,on="case_id",validate="one_to_one")
    donor["group_order"]=donor.donor_status.map(dict(zip(GROUPS,range(3))))
    donor["id_order"]=pd.to_numeric(donor.case_id,errors="raise")
    donor=donor.sort_values(["group_order","id_order"]).drop(columns=["group_order","id_order"])
    if cells.duplicated(["case_id","object_id"]).any():raise ValueError("Physical ID duplicate after concatenation")
    actual=manifest.get("cells_analysed")
    if isinstance(actual,int) and not isinstance(actual,bool) and audit.source_cells.sum()!=actual:
        raise ValueError("Source cell census differs from uniform_release.json")
    donor.to_csv(output/"data/donor_details.csv",index=False)
    mapping.to_csv(output/"data/identity_mapping.csv",index=False)
    raw=complete_counts(cells,donor,"raw_phenotype",mapping.raw_phenotype.tolist())
    leaf=complete_counts(cells,donor,"identity_leaf",sorted(mapping.identity_leaf.unique()))
    broad=complete_counts(cells,donor,"broad_category",BROAD_ORDER)
    for frame,key in [(raw,"raw_phenotype"),(leaf,"identity_leaf"),(broad,"broad_category")]:
        sums=frame.groupby("case_id").cells.sum().reindex(donor.case_id)
        if not np.array_equal(sums.to_numpy(),donor.included_cells.to_numpy()):raise ValueError(f"Nonexclusive {key} census")
        frame.to_csv(output/f"data/{key}_composition_by_donor.csv",index=False)
        disease_means(frame,key,"proportion").to_csv(output/f"data/{key}_composition_by_disease.csv",index=False)
    joined=cells.merge(donor[["case_id","donor_status"]],on="case_id",validate="many_to_one")
    joint=joined.groupby(["case_id","donor_status","identity_leaf","state_vector","detailed_category"],observed=True).size().rename("cells").reset_index()
    if joint.cells.sum()!=len(cells):raise ValueError("Joint identity-state categories are not a partition")
    joint.to_csv(output/"data/joint_identity_state_partition_by_donor.csv",index=False)
    joint.groupby(["donor_status","identity_leaf","state_vector","detailed_category"],observed=True).cells.sum().reset_index().to_csv(output/"data/joint_identity_state_counts_by_disease.csv",index=False)
    state=summarize_state(cells,donor,["ALL_CELLS",*sorted(mapping.identity_leaf.unique())],states)
    state.to_csv(output/"data/state_coverage_by_donor_identity.csv",index=False)
    state.groupby(["donor_status","identity_leaf","state"],observed=True).agg(donors_with_callable_cells=("positive_fraction_callable","count"),equal_donor_positive_fraction=("positive_fraction_callable","mean"),cells=("cells","sum"),callable_cells=("callable_cells","sum"),positive_cells=("positive_cells","sum"),uncallable_cells=("uncallable_cells","sum")).reset_index().to_csv(output/"data/state_coverage_by_disease_identity.csv",index=False)
    immune=leaf[leaf.identity_leaf.isin(groups["immune"])].copy()
    denominator=immune.groupby("case_id").cells.transform("sum")
    immune["immune_fraction"]=immune.cells.div(denominator.where(denominator>0))
    immune.to_csv(output/"data/immune_identity_composition_by_donor.csv",index=False)
    disease_means(broad,"broad_category","proportion").to_csv(output/"data/broad_category_composition_by_disease.csv",index=False)
    edge_known=not audit.acquisition_edge_status.str.startswith("unknown").any()
    scope=f"Source: {app.name}. Counts are unique canonical source cells after source QC"+(" and explicit acquisition-edge filtering." if edge_known else "; acquisition-edge eligibility was not supplied and is not asserted here.")
    render(donor,broad,disease_means(broad,"broad_category","proportion"),immune,state,groups["immune"],output,scope)
    record={"date":"2026-11-18","app_root":str(app),"source_status":manifest.get("status"),"source_git_commit":manifest.get("git_commit"),"source_cells":int(audit.source_cells.sum()),"included_cells":len(cells),"donors":len(donor),"disease_donors":donor.groupby("donor_status").size().to_dict(),"state_columns":states,"acquisition_edge_eligibility_known":edge_known,"acquisition_edge_scope":scope,"canonical_ids_unique":True,"identity_and_joint_state_partition_reconciled":True,"legacy_macrophages":"Checked-in LEGACY_MACROPHAGE_LABELS map only; no new typing or thresholding","missingness":"Nullable0/1/NA; positivity denominators are callable cells; zero populations are explicit and not unmeasured negatives","tests_performed":0,"Prism_exports":0,"biological_interpretation":False,"input_sha256":inputs,"script_sha256":sha(Path(__file__).resolve()),"donor_source_audit":audits}
    (output/"source_provenance.json").write_text(json.dumps(record,indent=2)+"\n")
    print(json.dumps({k:v for k,v in record.items() if k not in ["input_sha256","donor_source_audit"]},indent=2))


if __name__=="__main__":
    main()
