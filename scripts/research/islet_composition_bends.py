"""Plot changes in pooled islet subtype shares as the minimum analysed core size rises."""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

from islet_core_cell_threshold_figure import CONTEXT, DATA, ENDO, GRID, IMMUNE, INK, MUTED, ROOT, load_cohort


OUT = ROOT / "output/pdf/islet_composition_bends"
PANELS = (
    ("Endocrine cells in islet cores", "core", "endocrine", ENDO),
    ("Immune cells in islet cores", "core", "immune", IMMUNE),
    ("Immune cells in 20 µm bands", "peri", "immune", IMMUNE),
)


def cumulative_counts(islets):
    """Build nested threshold counts within each donor before pooling."""
    sizes = np.arange(2, int(islets.total_cells_core.max()) + 1)
    columns = ["retained_islets", "total_cells_core", "total_cells_peri"]
    for _, region, _, palette in PANELS:
        columns.extend(f"n_{region}_{cell}" for cell in palette)
    by_donor = []
    donors = []
    for donor, subset in islets.assign(retained_islets=1).groupby("case_id", sort=True):
        exact = subset.groupby(subset.total_cells_core)[columns].sum().reindex(sizes, fill_value=0)
        by_donor.append(exact.to_numpy()[::-1].cumsum(axis=0)[::-1])
        donors.append(donor)
    counts = np.stack(by_donor)
    pooled = pd.DataFrame(counts.sum(axis=0), index=pd.Index(sizes, name="minimum_core_cells"), columns=columns)
    pooled["retained_donors"] = (counts[:, :, 0] > 0).sum(axis=0)
    assert pooled.iloc[0].retained_islets == len(islets)
    assert np.array_equal(pooled.iloc[0][columns[1:]], islets[columns[1:]].sum())
    assert pooled.retained_islets.is_monotonic_decreasing
    return pooled, counts, np.array(donors)


def shares(counts):
    denom = counts.sum(axis=1, keepdims=True)
    return np.divide(100.0 * counts, denom, out=np.full(counts.shape, np.nan), where=denom > 0)


def fit_bend(k, y):
    """Choose one continuous broken line with a shared knot and subtype-specific slopes.

    Projecting each hinge off the intercept and slope gives the exact reduction
    in the joint residual sum of squares for each candidate knot.
    """
    assert np.isfinite(y).all() and len(k) > 21
    x = k.astype(float)
    linear = np.column_stack([np.ones(len(x)), x])
    inverse = np.linalg.pinv(linear)
    residual = y - linear @ (inverse @ y)
    candidates = x[10:-10]  # at least ten measured cutoffs strictly on either side
    hinges = np.maximum(x[:, None] - candidates, 0)
    hinges -= linear @ (inverse @ hinges)
    gain = ((hinges.T @ residual)**2).sum(axis=1) / (hinges**2).sum(axis=0)
    best = int(np.argmax(gain))
    error = (residual**2).sum()
    quad = np.column_stack([linear, x*x])
    smooth_residual = y - quad @ np.linalg.lstsq(quad, y, rcond=None)[0]
    return int(candidates[best]), float(gain[best]/error), float(1 - (smooth_residual**2).sum()/error)


def biggest_step(profile, start, end):
    """Percentage of the composition redistributed when k increases by one."""
    distance = 0.5 * np.abs(np.diff(profile[:end-start+1], axis=0)).sum(axis=1)
    idx = int(np.nanargmax(distance))
    return int(start + idx + 1), float(distance[idx])


def analyze(islets):
    curve, donor_counts, donors = cumulative_counts(islets)
    k = curve.index.to_numpy()
    full = curve.retained_donors.eq(len(donors)).to_numpy()
    extended = curve.retained_donors.ge(len(donors)-1).to_numpy()
    total = donor_counts.sum(axis=0)
    results = []
    for title, region, lineage, palette in PANELS:
        columns = [f"n_{region}_{cell}" for cell in palette]
        idx = curve.columns.get_indexer(columns)
        profile = shares(total[:, idx])
        curve[f"total_{region}_{lineage}"] = total[:, idx].sum(axis=1)
        for j, cell in enumerate(palette):
            curve[f"pct_within_{region}_{lineage}_{cell}"] = profile[:, j]
        bend, gain, smooth_gain = fit_bend(k[full], profile[full])
        extended_bend = fit_bend(k[extended], profile[extended])[0]
        loo = []
        for one in donor_counts:
            minus_one = (total-one)[full][:, idx]
            loo.append(fit_bend(k[full], shares(minus_one))[0])
        at_bend = profile[bend-k[0]]
        driver = int(np.argmax(np.abs(at_bend - profile[0])))
        _, early_distance = biggest_step(profile, k[0], 10)
        step, distance = biggest_step(profile, k[0], k[full][-1])
        tail_step, tail_distance = biggest_step(profile, k[0], k[-1])
        row = dict(composition=title, bend_core_cells=bend, fit_start=k[0], fit_end=k[full][-1],
                   islets_at_bend=curve.at[bend, "retained_islets"], donors_at_bend=curve.at[bend, "retained_donors"],
                   lineage_cells_or_memberships_at_bend=curve.at[bend, f"total_{region}_{lineage}"],
                   omit_one_donor_min=min(loo), omit_one_donor_max=max(loo),
                   extended_fit_end=k[extended][-1], extended_bend=extended_bend,
                   broken_line_error_reduction_vs_line=gain, quadratic_error_reduction_vs_line=smooth_gain,
                   largest_shift_to_bend_subtype=list(palette)[driver], subtype_pct_at_2=profile[0,driver],
                   subtype_pct_at_bend=at_bend[driver], subtype_pct_at_fit_end=profile[full][-1,driver],
                   max_step_from_2_to_10_pp=early_distance,
                   max_step_all_donors_to_k=step, max_step_all_donors_pp=distance,
                   max_step_full_sweep_to_k=tail_step, max_step_full_sweep_pp=tail_distance,
                   islets_after_full_sweep_step=curve.at[tail_step, "retained_islets"],
                   donors_after_full_sweep_step=curve.at[tail_step, "retained_donors"])
        row.update({f"bend_omitting_donor_{donor}": n for donor, n in zip(donors, loo)})
        results.append(row)
    return curve, pd.DataFrame(results)


def render(curve, results, out):
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "text.color": INK,
                         "axes.labelcolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED,
                         "pdf.fonttype": 42, "axes.linewidth": .65})
    fig = plt.figure(figsize=(15.6, 8.8), facecolor="white")
    def label(x, y, value, size=10, weight="normal", color=INK):
        return fig.text(x, y, value, va="center", fontsize=size, fontweight=weight, color=color)

    def rule(y):
        fig.add_artist(Line2D([.053, .966], [y, y], transform=fig.transFigure, color=GRID, lw=.8))

    def legend(x, y, palette):
        for name, color in palette.values():
            fig.add_artist(Line2D([x, x+.018], [y,y], transform=fig.transFigure, color=color, lw=3))
            t = label(x+.023, y, name, 9.1)
            x = t.get_window_extent(renderer=fig.canvas.get_renderer()).x1/fig.bbox.width + .025

    first = curve.iloc[0]
    limit = int(results.fit_end.iloc[0])
    plotted = curve.loc[:limit]
    title = "Islet composition changes at different minimum core-cell counts"
    label(.053, .951, title, 22, "bold")
    label(.053, .901, f"{int(first.retained_islets):,} islets at ≥2 analysed core cells. At ≥{limit} cells, {int(plotted.retained_islets.iloc[-1])} islets "
          f"remain across all {int(first.retained_donors)} donors. Each curve pools islets meeting the cutoff.", 11)
    rule(.865)
    label(.053, .839, "Curves show percentage-point changes from ≥2 cells. Dashed vertical lines mark the fitted change in slope for each composition.", 10, color=MUTED)
    legend(.053, .794, ENDO)
    legend(.405, .794, IMMUNE)
    for i, ((heading, region, lineage, palette), row) in enumerate(zip(PANELS, results.itertuples(index=False))):
        left = [.053, .365, .677][i]
        label(left, .739, f"{'ABC'[i]}   {heading}", 12.6, "bold")
        label(left, .702, f"Bend at {row.bend_core_cells} cells  ·  Omit-one-donor range {row.omit_one_donor_min}–{row.omit_one_donor_max}", 8.9, color=MUTED)
        ax = fig.add_axes([left+.014, .450, .270, .225])
        ax.grid(axis="y", color=GRID, lw=.6)
        ax.axhline(0, color="#89969c", lw=.8)
        ax.axvline(row.bend_core_cells, color="#343c40", lw=1.4, ls=(0,(4,3)))
        for cell, (_, color) in palette.items():
            values = plotted[f"pct_within_{region}_{lineage}_{cell}"]
            ax.plot(plotted.index, values-values.iloc[0], color=color, lw=1.9, drawstyle="steps-post")
        ax.set(xlim=(2,limit), ylim=(-10,10), yticks=[-8,-4,0,4,8],
               xticks=[2,25,50,75,100,125,150,limit], xlabel="Minimum analysed core cells per islet")
        ax.tick_params(length=0, pad=3, labelsize=8)
        ax.xaxis.label.set_size(8.5)
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color(GRID)
        name = palette[row.largest_shift_to_bend_subtype][0]
        verb = "rises" if row.subtype_pct_at_bend > row.subtype_pct_at_2 else "falls"
        label(left, .385, f"{name} share {verb} from {row.subtype_pct_at_2:.1f}% to {row.subtype_pct_at_bend:.1f}% "
              f"({row.islets_at_bend:,} islets at the bend).", 8.4)

    rule(.345)
    label(.053, .312, "How large is the biggest change from raising the cutoff by one cell?", 13.2, "bold")
    label(.053, .279, f"Step size is the sum of increases in subtype shares. Across the original 2–10 range, the largest islet step was "
          f"{results.max_step_from_2_to_10_pp.max():.2f} percentage points.", 9.4, color=MUTED)
    ax = fig.add_axes([.053, .124, .913, .132])
    ax.set_axis_off()
    xs = [.008, .30, .52, .74]
    heads = ["Composition", f"Largest step, cutoffs 2–{limit}", f"Largest step, cutoffs 2–{curve.index[-1]:,}", "Islets / donors after latter step"]
    for i, row in enumerate([None, *results.itertuples(index=False)]):
        height = 1/(len(results)+1)
        y = 1-(i+.5)*height
        if i==0 or i%2==0:
            ax.add_patch(Rectangle((0,y-height/2), 1, height, fc="#e6eef0" if i==0 else "#f3f6f6", ec="none"))
        if i:
            a, b = row.max_step_all_donors_to_k, row.max_step_full_sweep_to_k
            cells = [row.composition, f"{a-1} → {a}    ({row.max_step_all_donors_pp:.2f} pp)",
                     f"{b-1:,} → {b:,}    ({row.max_step_full_sweep_pp:.2f} pp)",
                     f"{row.islets_after_full_sweep_step} islets / {row.donors_after_full_sweep_step} donors"]
        else:
            cells = heads
        for x, value in zip(xs, cells):
            ax.text(x, y, value, fontsize=9.1, va="center", fontweight="bold" if i==0 else "normal")
    rule(.105)
    label(.053, .081, f"Fits use every integer minimum from 2 to {limit}, the range retaining all donors. One continuous broken line per subtype shares a bend within each panel.", 9.0)
    label(.053, .052, "The bend minimizes summed squared errors across subtypes and cutoffs, with ≥10 cutoffs on either side. Ranges show 20 refits, omitting one donor at a time.", 8.9)
    label(.053, .025, "Islet Explorer frozen v29 object inventory with v28 cell identities. Bands exclude all endocrine objects, including singles. Overlapping bands count each object's memberships.", 8.6, color=MUTED)
    for extension in ("pdf", "png"):
        fig.savefig(out/f"islet_composition_bends.{extension}", dpi=240, metadata={"Title":title})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=DATA)
    parser.add_argument("--context-dir", type=Path, default=CONTEXT, help="Per-donor cell-to-annotation ownership Parquets")
    parser.add_argument("--out", type=Path, default=OUT)
    args = parser.parse_args()
    features, _ = load_cohort(args.data, args.context_dir)
    islets = features.loc[features.object_class.eq("Islet") & features.total_cells_core.ge(2)]
    curve, summary = analyze(islets)
    args.out.mkdir(parents=True, exist_ok=True)
    curve.to_csv(args.out/"islet_composition_by_cutoff.csv", float_format="%.8g")
    summary.to_csv(args.out/"islet_composition_bend_estimates.csv", index=False, float_format="%.8g")
    render(curve, summary, args.out)


if __name__ == "__main__":
    main()
