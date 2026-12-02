"""Render the islet/cluster size sensitivity figure from the frozen object inventory."""
from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import StrMethodFormatter


ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data/development/uniform-20donor-v29-frozen"
CONTEXT = ROOT / "tmp/v24-replay/context"
OUTPUT = ROOT / "output/pdf/islet_core_cell_thresholds"
CUTOFFS = range(2, 11)
ENDO = {
    "Beta cell": ("Beta", "#5079a1"),
    "Alpha cell": ("Alpha", "#c1724d"),
    "Delta cell": ("Delta", "#80ad94"),
    "CHGA+ hormone-negative": ("CHGA+ hormone-negative", "#d9c694"),
}
IMMUNE = {
    "CD8a Tcell": ("CD8a T", "#6c5b9b"),
    "CD4 Tcell": ("CD4 T", "#bc93c5"),
    "B cell": ("B", "#e5bd59"),
    "Macrophage_LGALS3+": ("LGALS3+ macrophage", "#2e827e"),
    "Macrophage_LGALS3-": ("LGALS3− macrophage", "#a1c6ca"),
}
INK, MUTED, GRID = "#202e36", "#51636c", "#d9e0e2"
ISLET, CLUSTER = "#285967", "#d7a75b"


def exclude_band_singles(root, context_dir, inventory, cells, donor_objects):
    """Trace endocrine band memberships to the original Single annotation by cell ID."""
    band = cells.loc[cells.cell_region.eq("peri")]
    ownership = pd.read_parquet(context_dir / f"{inventory.image}.parquet",
                                columns=["object_id", "endocrine_object_class"]).set_index("object_id", verify_integrity=True)
    assert band.object_id.isin(ownership.index).all()
    single = band.object_id.map(ownership.endocrine_object_class).eq("EndocrineSingle").fillna(False)
    np.testing.assert_array_equal(single, band.phenotype.isin(ENDO))
    located = band.loc[single, ["x_um", "y_um", "phenotype", "object_id"]]
    lookup = located.set_index(["x_um", "y_um", "phenotype"], verify_integrity=True).object_id.to_dict()
    assert len(lookup) == inventory.singles_in_peri_bands

    # The display assigns a cell to one band. Each object export records its own memberships.
    endo_cols = [f"n_peri_{cell}" for cell in ENDO]
    counts = donor_objects[endo_cols]
    removed = counts.copy() * 0
    seen = set()
    for name in counts.index[counts.sum(axis=1).gt(0)]:
        matches = Counter()
        with (root / "cells" / f"{name}.csv").open() as handle:
            for row in csv.DictReader(handle):
                if row["cell_region"] == "peri" and row["phenotype"] in ENDO:
                    key = (float(row["X_centroid"]), float(row["Y_centroid"]), row["phenotype"])
                    seen.add(lookup[key])
                    matches[row["phenotype"]] += 1
        removed.loc[name] = [matches[cell] for cell in ENDO]
    assert removed.equals(counts) and seen == set(lookup.values())
    return removed


def load_cohort(root, context_dir=CONTEXT):
    manifest = json.loads((root / "uniform_release.json").read_text())
    assert set(ENDO) == set(manifest["label_groups"]["endocrine"])
    assert set(IMMUNE) == set(manifest["label_groups"]["immune"])
    labels = manifest["labels"]
    fields = ["islet_id", "case_id", "donor_status", "object_class", "total_cells_core", "total_cells_peri", "n_endocrine_core"]
    fields += [f"n_{region}_{cell}" for region in ("core", "peri") for cell in labels]
    features = pd.read_csv(root / "barlow_islet_features.csv", usecols=fields).set_index("islet_id", verify_integrity=True)
    spatial = pd.read_csv(root / "islet_spatial_lookup.csv").set_index("combined_islet_id", verify_integrity=True)
    assert set(features.index) == set(spatial.index)
    assert spatial.object_class.reindex(features.index).equals(features.object_class)
    features["area_um2"] = spatial.area_um2
    assert features.area_um2.gt(0).all()
    assert features.object_class.value_counts().to_dict() == manifest["by_object_class"]
    for region in ("core", "peri"):
        counts = features[[f"n_{region}_{label}" for label in labels]]
        assert counts.ge(0).all().all()
        assert counts.sum(axis=1).equals(features[f"total_cells_{region}"])
    assert features[[f"n_core_{label}" for label in ENDO]].sum(axis=1).equals(features.n_endocrine_core)

    # Check released core memberships independently against each donor's cell table.
    census = pd.read_csv(root / "census.csv").set_index("case_id", verify_integrity=True)
    assert set(features.case_id) == set(census.index)
    assert census.shape[0] == manifest["donors"]
    for donor, inventory in census.iterrows():
        cells = pd.read_parquet(root / "cell_types" / f"{donor}.parquet",
                                columns=["object_id", "phenotype", "islet_name", "cell_region", "x_um", "y_um"])
        assert cells.phenotype.isin(labels).all() and len(cells) == inventory.analysed
        core = cells.loc[cells.cell_region.eq("core")]
        observed = core.groupby(["islet_name", "phenotype"]).size().unstack(fill_value=0)
        observed.index = str(donor) + "_" + observed.index
        donor_objects = features.loc[features.case_id.eq(donor)]
        assert observed.index.isin(donor_objects.index).all()
        observed = observed.reindex(index=donor_objects.index, columns=labels, fill_value=0)
        assert np.array_equal(observed.to_numpy(), donor_objects[[f"n_core_{l}" for l in labels]].to_numpy())
        removed = exclude_band_singles(root, context_dir, inventory, cells, donor_objects)
        features.loc[removed.index, removed.columns] -= removed
        features.loc[removed.index, "total_cells_peri"] -= removed.sum(axis=1)
    assert features[[f"n_peri_{l}" for l in labels]].sum(axis=1).equals(features.total_cells_peri)
    return features, labels


def percentages(count, total):
    return 100 * count / total if total else np.nan


def summarize(objects, kind, cutoff, population, labels):
    cells = objects.total_cells_core
    row = dict(selection=kind, k=cutoff, population=population, objects=len(objects),
               donors=objects.case_id.nunique(), islets=objects.object_class.eq("Islet").sum(),
               clusters=objects.object_class.eq("EndocrineCluster").sum(),
               median_core_cells=cells.median(), median_area_um2=objects.area_um2.median())
    for status, key in [("ND", "nd"), ("Aab+", "aab_pos"), ("T1D", "t1d")]:
        row[f"{key}_objects"] = objects.donor_status.eq(status).sum()
    for region in ("core", "peri"):
        row[f"{region}_cells"] = objects[f"total_cells_{region}"].sum()
        for label in labels:
            row[f"n_{region}_{label}"] = objects[f"n_{region}_{label}"].sum()
        for group, palette in [("endocrine", ENDO), ("immune", IMMUNE)]:
            n = sum(row[f"n_{region}_{l}"] for l in palette)
            row[f"{region}_{group}_cells"] = n
            row[f"{region}_{group}_pct"] = percentages(n, row[f"{region}_cells"])
            if region == "peri" and group == "endocrine":
                assert n == 0
                continue
            for label in palette:
                row[f"pct_within_{region}_{group}_{label}"] = percentages(row[f"n_{region}_{label}"], n)
    return row


def build_summary(features, labels):
    features = features.loc[features.total_cells_core.ge(CUTOFFS.start)]
    rows = []
    for population, objects in [("Both", features), ("Islet", features[features.object_class.eq("Islet")]),
                                ("Cluster", features[features.object_class.eq("EndocrineCluster")])]:
        for k in CUTOFFS:
            for kind, selected in [("minimum", objects.total_cells_core.ge(k)), ("exact", objects.total_cells_core.eq(k))]:
                rows.append(summarize(objects[selected], kind, k, population, labels))
    table = pd.DataFrame(rows)
    table["k"] = table.k.astype("Int64")
    for column in ["objects", "core_cells", "peri_cells", "core_endocrine_cells", "peri_endocrine_cells",
                   "core_immune_cells", "peri_immune_cells"]:
        totals = table[table.selection.eq("minimum")].pivot(index="k", columns="population", values=column)
        assert totals.Both.equals(totals.Islet + totals.Cluster)
        assert totals.Both.is_monotonic_decreasing
        exact = table[table.selection.eq("exact") & table.population.eq("Both")].set_index("k")
        np.testing.assert_array_equal(totals.Both.values[:-1] - totals.Both.values[1:], exact[column].values[:-1])
    return table


def render(table, out):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
                         "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                         "pdf.fonttype": 42, "axes.linewidth": 0.65})
    fig = plt.figure(figsize=(15.6, 14.2), facecolor="white")
    left, right = .052, .961
    def label(x, y, s, size=10, weight="normal", color=INK, **kwargs):
        return fig.text(x, y, s, fontsize=size, fontweight=weight, color=color, va="center", **kwargs)

    def rule(y):
        fig.add_artist(Line2D([left, right], [y, y], transform=fig.transFigure, lw=.8, color=GRID))

    def legend(x, y, entries, size=8.6):
        renderer = fig.canvas.get_renderer()
        for name, color in entries:
            fig.add_artist(Rectangle((x, y-.0038), .007, .0076, transform=fig.transFigure, fc=color, ec="none"))
            txt = label(x+.0105, y, name, size)
            x = txt.get_window_extent(renderer=renderer).x1 / fig.bbox.width + .012

    def tidy(ax):
        ax.set_axisbelow(True)
        ax.grid(axis="y", color=GRID, linewidth=.65)
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        ax.tick_params(length=0, pad=4, labelsize=9)

    def group(selection, population="Both"):
        return table[table.selection.eq(selection) & table.population.eq(population)].sort_values("k")

    series, exact = group("minimum"), group("exact")
    x = series.k.to_numpy(dtype=int)
    ticks = list(map(str, x))
    first, last = series.iloc[0], series.iloc[-1]
    title = (f"Raising the minimum from {first.k} to {last.k} cells per core retains "
             f"{last.islets / first.islets:.0%} of islets and {last.clusters / first.clusters:.0%} of clusters")
    label(left, .967, title, 20, "bold")
    label(left, .939, f"{int(first.donors)} donors  ·  {int(first.objects):,} islets and clusters with ≥{first.k} analysed core cells  ·  "
          f"{int(first.core_cells):,} cells in their cores  ·  {int(first.peri_cells):,} cell memberships in their 20 µm bands", 11.5, color=MUTED)
    rule(.920)

    label(left, .896, "A   Objects retained at each minimum", 14, "bold")
    legend(left, .873, [("Islets", ISLET), ("Endocrine clusters", CLUSTER)])
    ax = fig.add_axes([left+.028, .723, .398, .135])
    tidy(ax)
    ax.bar(x, series.islets, .70, color=ISLET)
    ax.bar(x, series.clusters, .70, bottom=series.islets, color=CLUSTER)
    for pos, val in zip(x, series.objects):
        ax.text(pos, val+95, f"{val:,}", ha="center", va="bottom", fontsize=8.0)
    ax.set(xlim=(x[0]-.65, x[-1]+.65), ylim=(0, first.objects*1.12), yticks=[0, 2000, 4000], xticks=x, xticklabels=ticks)
    ax.yaxis.set_major_formatter(StrMethodFormatter("{x:,.0f}"))
    ax.set_xlabel("Minimum analysed core cells per object", labelpad=5)

    b_left = .535
    label(b_left, .896, "B   Retention relative to the two-cell minimum", 14, "bold")
    label(b_left, .873, "Each series starts at 100% of its total at ≥2 analysed core cells.", 10, color=MUTED)
    ax = fig.add_axes([b_left+.025, .723, .388, .135])
    tidy(ax)
    lines = [("core_cells", "Core cells", "#202020", "o", "-"),
             ("core_immune_cells", "Core immune cells", "#535353", "s", "--"),
             ("peri_cells", "Band memberships", "#6b6b6b", "^", "-."),
             ("objects", "Objects", "#333333", "D", ":")]
    for col, name, color, marker, style in lines:
        values = 100 * series[col] / first[col]
        ax.plot(x, values, color=color, lw=1.8, linestyle=style, marker=marker, ms=4.2, clip_on=False)
        ax.text(x[-1]+.35, values.iloc[-1], f"{name}  {values.iloc[-1]:.0f}%", fontsize=8.8, va="center", color=color)
    ax.set(xlim=(x[0]-.3, x[-1]+4.1), ylim=(0, 104), yticks=[0,25,50,75,100], xticks=x, xticklabels=ticks)
    ax.set_xlabel("Minimum analysed core cells per object", labelpad=5)

    rule(.680)
    label(left, .660, "C   Features of the retained dataset", 14, "bold")
    label(.383, .660, "Cutoffs use the number of core cells remaining after quality control and cell typing.", 9.5, color=MUTED)
    ax = fig.add_axes([left, .433, right-left, .209])
    ax.set_axis_off()
    ax.set(xlim=(0, 1), ylim=(0, 1))
    positions = np.linspace(.306, .966, len(series))
    rows = [
        ("Islets", series.islets, ",.0f"), ("Endocrine clusters", series.clusters, ",.0f"),
        ("Objects with exactly k core cells", exact.objects, ",.0f"),
        ("Median cells per core", series.median_core_cells, ",.0f"),
        ("Median core area (µm²)", series.median_area_um2, ",.0f"),
        ("Endocrine cells (% of core cells)", series.core_endocrine_pct, ".1f"),
        ("Band cell memberships", series.peri_cells, ",.0f"),
        ("Immune cells (% of core cells)", series.core_immune_pct, ".2f"),
        ("Immune cells (% of band memberships)", series.peri_immune_pct, ".2f"),
        ("Objects from T1D donors (%)", 100*series.t1d_objects/series.objects, ".1f"),
    ]
    dy = 1 / (len(rows)+1)
    ax.add_patch(Rectangle((0, 1-dy), 1, dy, fc="#e6eef0", ec="none"))
    def cell(px, py, s, **kw):
        ax.text(px, py, s, va="center", fontsize=9.3, **kw)
    cell(.008, 1-dy/2, "Minimum core cells (k)", fontweight="bold")
    for pos, tick in zip(positions, ticks):
        cell(pos, 1-dy/2, tick, ha="center", fontweight="bold")
    for i, (name, values, fmt) in enumerate(rows):
        y = 1 - (i+1.5)*dy
        if i % 2 == 1:
            ax.add_patch(Rectangle((0, y-dy/2), 1, dy, fc="#f3f6f6", ec="none"))
        cell(.008, y, name)
        for pos, v in zip(positions, values):
            cell(pos, y, "—" if pd.isna(v) else format(v, fmt), ha="center")

    rule(.417)
    label(left, .396, "D   Endocrine and immune composition", 14, "bold")
    label(left, .374, "Each bar shows subtype percentages within the indicated lineage and region. The bottom row pools islets and clusters of each exact core size.", 10, color=MUTED)
    starts, width = [.172, .448, .724], .232
    legend(starts[0], .357, list(ENDO.values())[:3], size=8.3)
    legend(starts[0], .342, list(ENDO.values())[3:], size=8.3)
    legend(starts[1], .348, IMMUNE.values(), size=8.3)
    columns = [("Endocrine in cores", "core", "endocrine", ENDO),
               ("Immune in cores", "core", "immune", IMMUNE),
               ("Immune in 20 µm bands", "peri", "immune", IMMUNE)]
    for start, (heading, _, _, _) in zip(starts, columns):
        label(start, .323, heading, 10.8, "bold")
    rows = [("Islets", "at least k core cells", "Islet", "minimum"),
            ("Clusters", "at least k core cells", "Cluster", "minimum"),
            ("Islets + clusters", "exactly k core cells", "Both", "exact")]
    series_top = .302
    for i, (name, descr, population, selection) in enumerate(rows):
        y = series_top - i*.085
        selected = group(selection, population)
        label(left, y-.023, name, 10.4, "bold")
        label(left, y-.039, descr, 8.7, color=MUTED)
        for start, (_, region, lineage, palette) in zip(starts, columns):
            ax = fig.add_axes([start, y-.057, width, .057])
            base = np.zeros(len(x))
            for k, (_, color) in palette.items():
                values = selected[f"pct_within_{region}_{lineage}_{k}"].to_numpy()
                ax.bar(x, values, .78, bottom=base, color=color, edgecolor="white", linewidth=.28)
                base += values
            ax.set(xlim=(x[0]-.55, x[-1]+.55), ylim=(0, 100), yticks=[0,100], yticklabels=["0","100%"],
                   xticks=x, xticklabels=ticks)
            ax.tick_params(length=0, pad=2, labelsize=7.6)
            ax.spines[:].set_visible(False)
    rule(.049)
    cluster10 = group("minimum", "Cluster").iloc[-1]
    label(left, .034, f"At ≥10 core cells, the {int(cluster10.objects)} clusters span {int(cluster10.donors)} donors. "
          f"Their cores contain {int(cluster10.core_immune_cells)} immune cells and their bands contain "
          f"{int(cluster10.peri_immune_cells)} immune cell memberships.", 9.0)
    label(left, .017, "Islet Explorer frozen v29 object inventory with v28 cell identities. Bands exclude all endocrine objects, including singles. Overlapping bands count each object's memberships.", 8.6, color=MUTED)
    fig.savefig(out / "islet_core_cell_thresholds.pdf", metadata={"Title": title})
    fig.savefig(out / "islet_core_cell_thresholds.png", dpi=225)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--context-dir", type=Path, default=CONTEXT, help="Per-donor cell-to-annotation ownership Parquets")
    parser.add_argument("--out", type=Path, default=OUTPUT)
    args = parser.parse_args()
    features, labels = load_cohort(args.data, args.context_dir)
    table = build_summary(features, labels)
    args.out.mkdir(parents=True, exist_ok=True)
    table.to_csv(args.out / "islet_core_cell_thresholds.csv", index=False, float_format="%.8g")
    render(table, args.out)


if __name__ == "__main__":
    main()
