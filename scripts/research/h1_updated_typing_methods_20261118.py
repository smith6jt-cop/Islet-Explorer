"""Source-independent adapters for the established H1 methods.

Importing this module reads no project data and performs no cohort fits. Callers
must bind an explicitly selected source, recount its current cells and geometry,
and record the planned comparison families before using these functions.
"""
from __future__ import annotations

import json
from typing import Mapping, Sequence
import warnings

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

from residual_influence_common_20261106 import donor_tests

GROUPS = ("ND", "Aab+", "T1D")
SIZE_BINS = ("<50 um", "50-<100 um", ">=100 um")
COUNTS = ("n_immune_core", "n_immune_peri", "n_immune_field20_100")
AREAS = ("core_area_um2", "peri_area_um2", "field20_100_area_um2")


def _require(frame: pd.DataFrame, columns: Sequence[str]) -> None:
    missing = set(columns) - set(frame)
    if missing:
        raise ValueError(f"Missing required columns: {sorted(missing)}")


def build_immune_mapping(immune_labels: Sequence[str], macrophage_labels=None) -> pd.DataFrame:
    """Keep the bound release's disjoint leaves; add labeled reference rollups.

    This deliberately refuses archived CD4/CD68/CD163 macrophage profile labels.
    Pooling their old counts cannot reproduce a freshly typed/QC-filtered root.
    Both accepted spellings of Gal3 signs remain separate source leaves when both
    occur; callers must never silently merge physical cells between releases.
    """
    labels = list(immune_labels)
    if not labels or len(labels) != len(set(labels)):
        raise ValueError("Immune source labels must be nonempty and unique")
    macros = list(macrophage_labels) if macrophage_labels is not None else [s for s in labels if "Macrophage" in s]
    if len(macros) != len(set(macros)) or not set(macros).issubset(labels):
        raise ValueError("Macrophage leaves must be a unique subset of immune leaves")
    known = {
        "Hematopoietic CD45+": ("hematopoietic_cd45_unsubtyped", "Hematopoietic CD45+"),
        "CD8a Tcell": ("cd8a_t_cell", "CD8a T cell"),
        "CD4 Tcell": ("cd4_t_cell", "CD4 T cell"),
        "B cell": ("b_cell", "B cell"),
        "T cell": ("t_cell_unsubtyped", "T cell (unsubtyped)"),
        "Immune": ("immune_unsubtyped", "Immune (unsubtyped)"),
        "Macrophage": ("macrophage_unsubtyped", "Macrophage (Gal3 unclassified)"),
        "Macrophage_LGALS3+": ("mac_lgals3pos", "Macrophage Gal3+"),
        "Macrophage_LGALS3-": ("mac_lgals3neg", "Macrophage Gal3-"),
        "Macrophage_Gal3+": ("mac_gal3pos", "Macrophage Gal3+"),
        "Macrophage_Gal3-": ("mac_gal3neg", "Macrophage Gal3-"),
    }
    unknown = set(labels) - set(known)
    if unknown:
        raise ValueError(f"Unregistered immune source labels require explicit mapping: {sorted(unknown)}")
    rows = [{"subtype_id": "all_immune", "subtype_label": "All immune cells", "subtype_family": "reference", "raw_labels": json.dumps(labels), "plot_order": 0, "mutually_exclusive_leaf": False}]
    for i, label in enumerate(labels, 1):
        sid, pretty = known[label]
        rows.append({"subtype_id": sid, "subtype_label": pretty,
                     "subtype_family": "macrophage_profile" if label in macros else "nonmacrophage",
                     "raw_labels": json.dumps([label]), "plot_order": i, "mutually_exclusive_leaf": True})
    if macros:
        rows.append({"subtype_id": "macrophage_all", "subtype_label": "Macrophage (all profiles)", "subtype_family": "macrophage_aggregate", "raw_labels": json.dumps(macros), "plot_order": len(labels)+1, "mutually_exclusive_leaf": False})
    result = pd.DataFrame(rows)
    if not result.subtype_id.is_unique:
        raise ValueError("Mapping produced duplicate subtype keys")
    return result


def derive_measurements(frame: pd.DataFrame) -> pd.DataFrame:
    """Recalculate every derived endpoint from supplied counts and actual areas."""
    _require(frame, [*COUNTS, *AREAS])
    d = frame.copy()
    counts = d[list(COUNTS)].to_numpy(float)
    if not np.isfinite(counts).all() or (counts < 0).any() or not np.equal(counts, np.floor(counts)).all():
        raise ValueError("Immune counts must be finite nonnegative integers")
    areas = d[list(AREAS)].to_numpy(float)
    if not np.isfinite(areas).all() or (areas < 0).any():
        raise ValueError("Compartment areas must be finite and nonnegative")
    for col, region, area in zip(COUNTS, ["core", "peri", "field20_100"], AREAS):
        if ((d[area] == 0) & (d[col] > 0)).any():
            raise ValueError(f"Positive {region} count has zero observation area")
        d[f"immune_density_{region}_mm2"] = d[col] * 1e6 / d[area].where(d[area] > 0)
    d["n_immune_nearby"] = d.n_immune_core + d.n_immune_peri
    d["subtype_present_nearby"] = d.n_immune_nearby > 0
    d["immune_localization_fraction"] = d.n_immune_core / d.n_immune_nearby.where(d.subtype_present_nearby)
    d["equivalent_diameter_um"] = np.sqrt(4 * d.core_area_um2 / np.pi)
    d["size_bin"] = pd.cut(d.equivalent_diameter_um, [0, 50, 100, np.inf], right=False, labels=SIZE_BINS)
    d.loc[d.core_area_um2 == 0, "size_bin"] = np.nan
    return d


def _explicit_flag(frame: pd.DataFrame, column: str) -> pd.Series:
    _require(frame, [column])
    values = frame[column]
    present = values.dropna()
    if not present.isin([True, False, 0, 1]).all():
        raise ValueError(f"{column} must contain explicit Boolean/0/1 flags; strings are not flags")
    return values.eq(True).fillna(False).astype(bool)


def eligibility_mask(frame: pd.DataFrame, endpoint="regression", beta_subset="all") -> pd.Series:
    """Apply endpoint-specific support, preserving observed zero densities.

    Uses explicitly computed corrected completeness flags. It does not create
    image-edge masks, change the one-pixel area allowance, or infer completeness
    from missing metadata. No old minimum field-area threshold is introduced.
    """
    _require(frame, ["core_area_um2", "n_beta_core"])
    keep = _explicit_flag(frame, "core_complete") & frame.core_area_um2.gt(0)
    if endpoint == "core_density":
        _require(frame, ["immune_density_core_mm2"])
        keep &= np.isfinite(frame.immune_density_core_mm2)
    elif endpoint in ("allocation", "regression"):
        _require(frame, ["peri_area_um2", "n_immune_nearby", "immune_localization_fraction"])
        keep &= _explicit_flag(frame, "neighborhood_complete_20_corrected")
        keep &= frame.peri_area_um2.gt(0) & frame.n_immune_nearby.gt(0) & np.isfinite(frame.immune_localization_fraction)
        if endpoint == "regression":
            _require(frame, ["field20_100_area_um2", "immune_density_field20_100_mm2", "beta_density_mm2"])
            keep &= _explicit_flag(frame, "neighborhood_complete_100_corrected")
            keep &= frame.field20_100_area_um2.gt(0) & np.isfinite(frame.immune_density_field20_100_mm2) & np.isfinite(frame.beta_density_mm2)
    else:
        raise ValueError(f"Unknown endpoint {endpoint}")
    if beta_subset == "positive":
        keep &= frame.n_beta_core.gt(0)
    elif beta_subset == "absent":
        keep &= frame.n_beta_core.eq(0)
    elif beta_subset != "all":
        raise ValueError(f"Unknown Beta subset {beta_subset}")
    return keep.astype(bool)


def fit_donor_associations(frame: pd.DataFrame, adjusted: bool, metadata=None, cohort=None):
    """Established Nov6 donor OLS in common units; one coefficient per donor.

    Input is one isolated object-class/subtype population after eligibility and
    Beta-subset selection. An optional cohort enumerates empty donors in audit
    output. Constant-response algebraic slopes are retained, with individual
    uncertainty absent, as in the existing residual-diagnostic correction.
    """
    _require(frame, ["case_id", "donor_status", "islet_id", "immune_localization_fraction", "beta_density_mm2", "immune_density_field20_100_mm2"])
    if frame.duplicated(["case_id", "islet_id"]).any():
        raise ValueError("An isolated fit contains duplicate physical object rows")
    meta = dict(metadata or {})
    co = frame[["case_id", "donor_status"]].drop_duplicates() if cohort is None else cohort[["case_id", "donor_status"]].drop_duplicates()
    if not co.case_id.is_unique:
        raise ValueError("A donor has conflicting disease metadata")
    if not set(frame.case_id).issubset(set(co.case_id)):
        raise ValueError("Fit donor missing from the supplied cohort")
    if not set(co.donor_status).issubset(GROUPS):
        raise ValueError("Unrecognized disease group")
    expected = co.set_index("case_id").donor_status
    if not frame.donor_status.eq(frame.case_id.map(expected)).all():
        raise ValueError("Fit and cohort disease metadata differ")
    rows, inputs = [], []
    for donor in co.itertuples(index=False):
        raw = frame[frame.case_id == donor.case_id]
        valid = np.isfinite(raw[["immune_localization_fraction", "beta_density_mm2", "immune_density_field20_100_mm2"]]).all(axis=1)
        q = raw[valid].copy()
        if ((q.immune_localization_fraction < 0) | (q.immune_localization_fraction > 1) | (q.immune_density_field20_100_mm2 < 0)).any():
            raise ValueError("Invalid fraction or regional density")
        x = q.immune_localization_fraction.to_numpy(float) * 100
        y = q.beta_density_mm2.to_numpy(float)
        z = np.log1p(q.immune_density_field20_100_mm2.to_numpy(float))
        active = bool(adjusted and len(z) > 1 and np.std(z, ddof=1) > 1e-12)
        X = np.column_stack([np.ones(len(q)), x, z]) if active else np.column_stack([np.ones(len(q)), x])
        rank = int(np.linalg.matrix_rank(X)) if len(q) else 0
        df = len(q) - X.shape[1]
        row = {**meta, "case_id": donor.case_id, "donor_status": donor.donor_status,
               "n_input_objects": len(raw), "n_objects": len(q), "excluded_nonfinite": int((~valid).sum()),
               "parameters": X.shape[1], "rank": rank, "residual_df": df,
               "field_adjustment_active": active, "estimable": False, "reason": "",
               "value": np.nan, "SE": np.nan, "lower": np.nan, "upper": np.nan,
               "response_constant": bool(len(y) and np.ptp(y) == 0)}
        if len(q) < 3 or df < 1:
            row["reason"] = "Insufficient observations for positive residual degrees of freedom"
        elif rank != X.shape[1]:
            row["reason"] = "Exposure or nuisance term is not independently estimable"
        else:
            fit = sm.OLS(y, X).fit()
            nuisance = X[:, [0, 2]] if active else X[:, [0]]
            xr = x - nuisance @ np.linalg.lstsq(nuisance, x, rcond=None)[0]
            yr = y - nuisance @ np.linalg.lstsq(nuisance, y, rcond=None)[0]
            direct = float(xr @ yr / (xr @ xr))
            if not np.isclose(direct, fit.params[1], rtol=1e-8, atol=1e-8):
                raise ValueError("Independent exposure coefficient verification failed")
            row.update(estimable=True, value=float(fit.params[1]), independent_slope=direct,
                       independent_error=abs(direct-fit.params[1]))
            if not row["response_constant"]:
                row.update(SE=float(fit.bse[1]), lower=float(fit.conf_int()[1, 0]), upper=float(fit.conf_int()[1, 1]))
            q["core_fraction_percent"] = x
            q["log_field_density"] = z
            q["field_adjustment_active"] = active
            for key, value in meta.items():
                q[key] = value
            inputs.append(q)
        rows.append(row)
    return pd.DataFrame(rows), pd.concat(inputs, ignore_index=True) if inputs else frame.iloc[:0].copy()


def disease_comparisons(values: pd.DataFrame, metadata=None, include_rank=True):
    """Existing donor-level Welch/t and optional rank companions, no BH yet."""
    _require(values, ["case_id", "donor_status", "value"])
    if values.case_id.duplicated().any():
        raise ValueError("Disease comparison must contain one value per donor")
    if not set(values.donor_status).issubset(GROUPS):
        raise ValueError("Unrecognized disease group")
    use = values[np.isfinite(values.value)].copy()
    if "estimable" in use:
        use = use[use.estimable.eq(True)]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        tests = donor_tests(use, dict(metadata or {}))
    if len(tests):
        # The corrected Nov6 report excludes wholly constant comparisons rather
        # than displaying a degenerate p=1 or an infinitely precise mean test.
        keep=[]
        for row in tests.itertuples():
            participating = [row.group_1,row.group_2] if row.kind=="pair" else [row.group_1] if row.kind=="within" else list(GROUPS)
            x=use.loc[use.donor_status.isin(participating),"value"].to_numpy(float)
            keep.append(bool(len(x)>1 and np.ptp(x)>0))
        tests=tests.loc[keep].copy()
        tests["calculation_warnings"]=" | ".join(sorted({str(w.message) for w in caught}))
    if len(tests) and not include_rank:
        tests = tests[tests.test.isin(["Welch ANOVA", "Welch t-test", "One-sample t-test"])].copy()
    means = []
    for group in GROUPS:
        x = use.loc[use.donor_status == group, "value"].to_numpy(float)
        n = len(x)
        mean = float(x.mean()) if n else np.nan
        se = float(stats.sem(x)) if n > 1 else np.nan
        margin = stats.t.ppf(.975, n-1) * se if n > 1 else np.nan
        means.append({**dict(metadata or {}), "donor_status": group, "n_donors": n,
                      "mean": mean, "SE": se, "lower": mean-margin, "upper": mean+margin})
    return tests, pd.DataFrame(means)


def adjust_planned_families(tests: pd.DataFrame, family_columns: Sequence[str], planned_sizes: Mapping[tuple, int]) -> pd.DataFrame:
    """BH includes every declared slot; missing tests remain missing, not p=1.

    ``planned_sizes`` maps each complete family key to its pre-fit slot count.
    Test type must be a family column, keeping mean and rank tests separate.
    """
    _require(tests, ["test", "p_value", *family_columns])
    if "test" not in family_columns:
        raise ValueError("Test type must remain a separate multiplicity family")
    out = tests.copy()
    out["p_adjusted"] = np.nan
    out["planned_slots"] = pd.Series(index=out.index, dtype="Int64")
    out["adjustment_family"] = ""
    for key, indices in out.groupby(list(family_columns), dropna=False, sort=False).groups.items():
        key = key if isinstance(key, tuple) else (key,)
        if key not in planned_sizes:
            raise ValueError(f"Undeclared multiplicity family: {key}")
        slots = planned_sizes[key]
        if not isinstance(slots, (int, np.integer)) or slots < 1 or len(indices) > slots:
            raise ValueError(f"Invalid planned family size for {key}: {slots}")
        p = out.loc[indices, "p_value"].to_numpy(float)
        valid = np.isfinite(p)
        if ((p[valid] < 0) | (p[valid] > 1)).any():
            raise ValueError("p values must lie in [0,1]")
        if valid.any():
            corrected = multipletests(np.r_[p[valid], np.ones(slots-int(valid.sum()))], method="fdr_bh")[1][:valid.sum()]
            out.loc[np.asarray(list(indices))[valid], "p_adjusted"] = corrected
        out.loc[indices, "planned_slots"] = slots
        out.loc[indices, "adjustment_family"] = json.dumps(dict(zip(family_columns, key)), sort_keys=True)
    return out


def exclusive_state_census(cells: pd.DataFrame, identity_col="phenotype", state_cols=("Ki67_pos",), group_cols=("case_id", "donor_status")):
    """Disjoint identity × complete-state-vector census; no state marginals added.

    Missing state values become an explicit uncallable state category rather than
    negatives. Physical UUIDs must already be unique in each donor. Input rows
    are the caller's explicitly selected eligible universe; no hidden filtering.
    """
    _require(cells, ["case_id", "object_id", identity_col, *group_cols, *state_cols])
    if cells.duplicated(["case_id", "object_id"]).any():
        raise ValueError("Duplicate physical cell IDs in census")
    if cells[identity_col].isna().any() or cells[identity_col].astype(str).eq("").any():
        raise ValueError("Every census cell needs an explicit identity leaf")
    d = cells[list(group_cols)+[identity_col]+list(state_cols)].copy()
    for state in state_cols:
        present = d[state].dropna()
        if not present.isin([0, 1, False, True]).all():
            raise ValueError(f"State {state} contains nonbinary values")
        d[state] = d[state].map({0: "negative", 1: "positive"}).fillna("uncallable")
    groupby = [*group_cols, identity_col, *state_cols]
    counts = d.groupby(groupby, dropna=False, observed=True).size().rename("cells").reset_index()
    denominators = d.groupby(list(group_cols), dropna=False, observed=True).size().rename("eligible_cells").reset_index()
    counts = counts.merge(denominators, on=list(group_cols), validate="many_to_one")
    counts["proportion"] = counts.cells / counts.eligible_cells
    if not np.allclose(counts.groupby(list(group_cols)).proportion.sum(), 1):
        raise ValueError("Exclusive state partition does not reconcile")
    return counts


def protocol_skeleton() -> dict:
    """Method-only specification; caller must supply source and exact families."""
    return {
        "date": "2026-11-18", "source_binding": None, "execution_status": "UNBOUND_NO_COHORT_FITS",
        "baseline_methods": "revised_h1_20261106 + filter_corrected_h1_h5_20261106",
        "primary": "Donor field-adjusted OLS in Beta-positive, type-exposed complete objects; physical Islets and EndocrineClusters separate",
        "formula": "beta_density_mm2 ~ 100*immune_localization_fraction + log1p(immune_density_field20_100_mm2)",
        "units": "Beta cells/mm2 per percentage point core fraction; no donor z-scaling",
        "companion_variants": ["Unadjusted slope in the same Beta-positive population", "All-object broad-immune field-adjusted slope", "Beta-absent Islet core density and core allocation"],
        "replication": "One coefficient or donor mean per donor; Welch ANOVA and Welch pairs primary; existing rank tests separate companions",
        "eligibility": "Core density requires core completeness only; allocation additionally20um complete and nonzero pool; donor regression additionally100um complete and positive observed areas",
        "size": {"bins_um": list(SIZE_BINS), "scope": "Descriptive, not a new three-way interaction or significance family"},
        "states": "Accepted measured binary flags remain attributes; identity-by-full-state-vector census is disjoint; uncallable retained explicitly",
        "multiplicity": "Caller freezes exact planned slots from bound taxonomy/classes before fits; separate test, variant, broad/subtype/state scope families; no data-dependent shrinkage",
        "restrictions": ["No quantitative INS endpoint", "No independent biological interpretation", "No Prism exports until approved", "No source data, typing or geometry edits"],
    }
