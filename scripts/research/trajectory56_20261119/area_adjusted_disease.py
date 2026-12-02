"""Compare donors' fitted pseudotimes at the cohort median islet area."""
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata

out = Path(__file__).resolve().parents[3] / "output/trajectory56_20261119"
data = pd.read_csv(out / "analyzed_objects.csv")
groups = ["ND", "Aab+", "T1D"]
colors = ["#25678a", "#ae690d", "#923e69"]
reference = data.area_um2.median()
fig, axes = plt.subplots(1, 3, figsize=(11, 4), sharex=True, sharey=True)
rows = []
for ax, group, color in zip(axes, groups, colors):
    subset = data[data.donor_status == group]
    ax.scatter(subset.pseudotime_oriented, subset.area_um2, s=8, color=color, alpha=.19, linewidths=0)
    for donor, cells in subset.groupby("case_id"):
        area = cells.area_um2.to_numpy()
        pt = cells.pseudotime_oriented.to_numpy()
        assert area.min() < reference < area.max()
        x = np.log2(area / reference)
        slope, fitted = np.polyfit(x, pt, 1)
        # Sensitivity: median among the nearest third of this donor's islets by log area.
        nearest = np.argsort(abs(x))[:int(np.ceil(len(x) / 3))]
        rows.append((group, donor, len(x), fitted, slope, np.median(pt[nearest])))
        ends = np.array([area.min(), area.max()])
        ax.plot(fitted + slope * np.log2(ends / reference), ends, color=color, alpha=.73, lw=1)
        ax.scatter(fitted, reference, s=23, c=color, edgecolors="white", linewidth=.5, zorder=4)
    ax.axhline(reference, c="#444444", ls=":", lw=1)
    ax.set(yscale="log", title=f"{group}  ·  {subset.case_id.nunique()} donors", xlim=(-.04, 1.04))
    ax.spines[["top","right"]].set_visible(False)
axes[0].set_ylabel("Islet area (µm², log scale)")
fig.supxlabel("56-feature pseudotime")
fig.suptitle("Islet area and pseudotime by disease group")
fig.tight_layout()
for ext in ["pdf", "png"]:
    fig.savefig(out / f"area_pseudotime_by_disease.{ext}", dpi=220, bbox_inches="tight")
donors = pd.DataFrame(rows, columns=["status","donor","islets","adjusted_pt","slope_per_doubling","local_median"])
donors.to_csv(out / "disease_area_adjusted_donors.csv", index=False)
for metric in ["adjusted_pt","local_median"]:
    ranks = rankdata(donors[metric])
    indices = [np.flatnonzero(donors.status == group) for group in groups]
    def statistic(r):
        return sum(r[..., ids].sum(axis=-1)**2/len(ids) for ids in indices)
    observed = statistic(ranks)
    rng = np.random.default_rng(123)
    extreme = 0
    for _ in range(100):
        sims = rng.permuted(np.broadcast_to(ranks,(1000,len(ranks))),axis=1)
        extreme += (statistic(sims) >= observed - 1e-9).sum()
    print(metric, "omnibus permutation p", (1+extreme)/100001)
    print(donors.groupby("status")[metric].median())
    pairs = []
    for a,b in combinations(groups,2):
        u = donors.loc[donors.status == a,metric]
        v = donors.loc[donors.status == b,metric]
        pairs.append((mannwhitneyu(u,v,method="exact").pvalue,a,b))
    holm = 0
    for i,(p,a,b) in enumerate(sorted(pairs)):
        holm = min(1,max(holm,(len(pairs)-i)*p))
        print(a,b,"raw",p,"Holm",holm)
