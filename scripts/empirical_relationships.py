"""empirical_relationships.py — brute-force search for empirical relations
between scaling exponents.

For each parameter set (and optionally each multi-threshold variant), build a
wide row of exponent values: input parameters (H, C1, α), theoretical K(q)
for q=2,3, measured spectrum/Haar/Rényi-sandbox/individual fractal/individual
correlation/size-distribution slopes (one column per exponent; q-indexed
quantities become separate columns).

Then for every (target, predictor) and (target, predictor_a, predictor_b)
combination, fit five functional forms

    A.  a = x1·b + x2                       (linear single)
    B.  a = x1·b + x2·c + x3                (linear two)
    C.  a = x1·(b·c) + x2                   (product single feature)
    D.  log a = x1·log b + x2               (log-log single)
    E.  log a = x1·log b + x2·log c + x3    (log-log multilinear)

Rank candidates by adjusted R² and leave-one-case-out R² (via the hat-matrix
shortcut). Emit a CSV with every regression and a top-candidates CSV with
within-family pairs flagged. Plot top non-trivial candidates as (9, 4)
two-panel figures: target vs predicted (left), residual vs predicted (right).
"""

import argparse
import glob
import itertools
import os
import re

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import xarray as xr
from scaleinvariance import K_analytic

from binary_io import write_table_binary
from colors import PALETTE, ROLE, palette_cmap


def _expand_coef(df):
    """Replace the comma-separated `coef` string column with coef_1/2/3 floats."""
    if "coef" not in df.columns:
        return df
    parts = df["coef"].str.split(",", expand=True)
    parts = parts.apply(pd.to_numeric, errors="coerce")
    parts.columns = [f"coef_{i+1}" for i in range(parts.shape[1])]
    return pd.concat(
        [df.drop(columns=["coef"]).reset_index(drop=True),
         parts.reset_index(drop=True)],
        axis=1,
    )

# ---------------------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------------------

RESULTS_DIR = "analysis-results/4096"
FIGURES_DIR = "figures/empirical_relationships"
TABLES_DIR = "site/too-many-exponents-assets/empirical_relationships"
FIT_FRACTION = 0.25
MIN_ROWS = 6  # minimum non-NaN rows for a regression to run

RENYI_QS = np.round(np.arange(0, 5.25, 0.25), 2)
SF_HAAR_QS = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
K_QS = [2.0, 3.0]
SIZE_DIST_METRICS = ["area", "perim", "width", "nested_perim"]
IND_FRAC_VARIANTS = [
    "filled_pa", "unfilled_pa",
    "filled_pw", "unfilled_pw",
    "filled_ph", "unfilled_ph",
]


# ---------------------------------------------------------------------------
# Slope fitting (central FIT_FRACTION of log range)
# ---------------------------------------------------------------------------

def _slope_window(x_log, y_log, fraction=FIT_FRACTION):
    mask = np.isfinite(x_log) & np.isfinite(y_log)
    if mask.sum() < 3:
        return np.nan
    x, y = x_log[mask], y_log[mask]
    lo, hi = x.min(), x.max()
    c = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo) * fraction
    sel = (x >= c - half) & (x <= c + half)
    if sel.sum() < 2:
        return np.nan
    slope, _ = np.polyfit(x[sel], y[sel], 1)
    return float(slope)


def _slope_curve(ds, xname, yname, x_is_log, y_is_log):
    """Return slope of (transformed) y vs (transformed) x.

    `*_is_log` flags say whether the stored variable is already on a log10
    scale — if False, we apply np.log10 here.
    """
    if xname not in ds.data_vars or yname not in ds.data_vars:
        return np.nan
    x = np.asarray(ds[xname].values, dtype=float)
    y = np.asarray(ds[yname].values, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        lx = x if x_is_log else np.log10(x)
        ly = y if y_is_log else np.log10(y)
    return _slope_window(lx, ly)


# ---------------------------------------------------------------------------
# Per-file exponent extraction
# ---------------------------------------------------------------------------

def extract_exponents(ds):
    """Return a dict of {column: scalar} of all exponents for one .nc."""
    attrs = ds.attrs
    H = float(attrs["H"])
    C1 = float(attrs["C1"])
    alpha = float(attrs["alpha"]) if "alpha" in attrs else np.nan
    out = {"H": H, "C1": C1, "alpha": alpha}

    # Theoretical K(q): 0 for fBm, K_analytic(q, C1, α) otherwise.
    for q in K_QS:
        out[f"K_q{q:g}"] = 0.0 if C1 == 0 else float(K_analytic(q, C1, alpha))

    # β: spectrum slope of log y vs log x is −β.
    s = _slope_curve(ds, "spectrum_x", "spectrum_y", False, False)
    out["beta"] = -s if np.isfinite(s) else np.nan

    # Haar fluctuation ξ_h(q). q=1 stored in haar_x/y; other q under
    # haar_order_q{q}_x/y.
    for q in SF_HAAR_QS:
        if q == 1.0:
            out[f"xi_h_q{q:g}"] = _slope_curve(ds, "haar_x", "haar_y",
                                               False, False)
        else:
            out[f"xi_h_q{q:g}"] = _slope_curve(
                ds, f"haar_order_q{q:g}_x", f"haar_order_q{q:g}_y",
                False, False,
            )

    # Sandbox Rényi (interior_circles_only=False), level set.
    for q in RENYI_QS:
        yn = f"sandbox_renyi_open_q{q:g}_y"
        if yn not in ds.data_vars:
            out[f"D_sandbox_q{q:g}"] = np.nan
            continue
        if q == 1.0:
            # stored as <log10 M(r)>; slope vs log10(r) gives D_1 directly.
            out[f"D_sandbox_q{q:g}"] = _slope_curve(
                ds, "sandbox_renyi_open_x", yn, False, True,
            )
        else:
            s = _slope_curve(ds, "sandbox_renyi_open_x", yn, False, False)
            out[f"D_sandbox_q{q:g}"] = s / (q - 1) if np.isfinite(s) else np.nan

    # Sandbox Rényi, exceedance set (set='ones').
    for q in RENYI_QS:
        yn = f"sandbox_renyi_open_excd_q{q:g}_y"
        if yn not in ds.data_vars:
            out[f"D_sandbox_excd_q{q:g}"] = np.nan
            continue
        if q == 1.0:
            out[f"D_sandbox_excd_q{q:g}"] = _slope_curve(
                ds, "sandbox_renyi_open_excd_x", yn, False, True,
            )
        else:
            s = _slope_curve(
                ds, "sandbox_renyi_open_excd_x", yn, False, False,
            )
            out[f"D_sandbox_excd_q{q:g}"] = (
                s / (q - 1) if np.isfinite(s) else np.nan
            )

    # Individual fractal dimensions — _x and _y already log10. Slope = D.
    for variant in IND_FRAC_VARIANTS:
        out[f"D_ind_{variant}"] = _slope_curve(
            ds, f"ind_frac_{variant}_x", f"ind_frac_{variant}_y", True, True,
        )

    # Individual correlation dimensions (largest cloud, filled / unfilled).
    out["D_corr_filled"] = _slope_curve(
        ds, "ind_corr_dim_x", "ind_corr_dim_y", False, False,
    )
    out["D_corr_unfilled"] = _slope_curve(
        ds, "ind_corr_dim_unfilled_x", "ind_corr_dim_unfilled_y",
        False, False,
    )

    # Size distributions: _x stored as log10(bin_mid); _good as raw counts.
    # Slope is the count-density exponent in log-spaced bins.
    for m in SIZE_DIST_METRICS:
        out[f"size_dist_{m}"] = _slope_curve(
            ds, f"size_dist_{m}_x", f"size_dist_{m}_good", True, False,
        )

    return out


# ---------------------------------------------------------------------------
# Family classification — used to flag within-family (trivial) candidates
# ---------------------------------------------------------------------------

def family_of(col):
    if col in ("H", "C1", "alpha"):
        return "input"
    if col == "q":
        return "q"
    if col.startswith("K_q") or col == "K":
        return "K"
    if col == "beta":
        return "spectrum"
    if col.startswith("xi_h") or col == "xi_h":
        return "haar"
    if col.startswith("D_sandbox_excd") or col == "D_sandbox_excd":
        return "renyi_excd"
    if col.startswith("D_sandbox") or col == "D_sandbox":
        return "renyi"
    if col.startswith("D_ind"):
        return "ind_frac"
    if col.startswith("D_corr"):
        return "corr"
    if col.startswith("size_dist"):
        return "size_dist"
    return "other"


# ---------------------------------------------------------------------------
# DataFrame construction
# ---------------------------------------------------------------------------

GEOM_PREFIXES = (
    "D_sandbox_", "D_ind_", "D_corr_", "size_dist_",
)


def _is_geom(col):
    return any(col.startswith(p) for p in GEOM_PREFIXES)


def build_table(threshold_mode):
    """Build the wide exponent table.

    threshold_mode:
        "canonical" — one row per canonical .nc (excludes _mt_* files).
        "pooled"    — canonical rows + one row per _mt_* file. Continuous-
                      field columns (H, C1, α, K(q), β, ξ_h(q)) are copied
                      from the canonical row to each threshold variant.
    """
    files = sorted(glob.glob(os.path.join(RESULTS_DIR, "*.nc")))
    canon_files = [f for f in files if "_mt_" not in os.path.basename(f)]
    mt_files = [f for f in files if "_mt_" in os.path.basename(f)]

    canon_rows = {}
    for path in canon_files:
        with xr.open_dataset(path) as ds:
            row = extract_exponents(ds)
        case = os.path.basename(path)[:-3]  # strip ".nc"
        row["case"] = case
        row["threshold_tag"] = "canonical"
        canon_rows[case] = row

    rows = list(canon_rows.values())

    if threshold_mode == "pooled":
        canon_keys = set(canon_rows)
        for path in mt_files:
            base = os.path.basename(path)
            m = re.match(r"^(.+?)_mt_(.+)\.nc$", base)
            if not m:
                continue
            case, thr_tag = m.group(1), m.group(2)
            if case not in canon_keys:
                continue
            with xr.open_dataset(path) as ds:
                geom = extract_exponents(ds)
            row = dict(canon_rows[case])
            # Override geometric columns with threshold-specific values.
            for k, v in geom.items():
                if _is_geom(k):
                    row[k] = v
            row["threshold_tag"] = thr_tag
            row["case"] = f"{case}__{thr_tag}"
            rows.append(row)

    df = pd.DataFrame(rows)
    # Reorder so identifier columns come first.
    id_cols = ["case", "threshold_tag"]
    other = [c for c in df.columns if c not in id_cols]
    return df[id_cols + other]


# Q grid for q-pooled mode. Subset of Rényi grid where Haar is also defined;
# K(q) is computed analytically at any q.
Q_POOLED_GRID = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]


def build_q_pooled_table(threshold_mode, q_grid=Q_POOLED_GRID):
    """Long table: one row per (case[, threshold], q) tuple.

    The four q-indexed quantities (ξ_h, D_sandbox, D_sandbox_excd, K) collapse
    into one column each whose value depends on the row's q. Non-q-indexed
    quantities (H, C1, α, β, individual frac dims, etc.) are repeated across
    q-rows for the same case.
    """
    wide = build_table(threshold_mode)
    # Identify which columns to copy as-is vs which to swap for the q-indexed
    # value at the row's q.
    drop_prefixes = ("K_q", "xi_h_q", "D_sandbox_q", "D_sandbox_excd_q")
    scalar_cols = [c for c in wide.columns
                   if c not in ("case", "threshold_tag")
                   and not any(c.startswith(p) for p in drop_prefixes)]

    rows = []
    for _, wrow in wide.iterrows():
        for q in q_grid:
            qs = f"{q:g}"
            r = {"case": wrow["case"], "threshold_tag": wrow["threshold_tag"],
                 "q": float(q)}
            for col in scalar_cols:
                r[col] = wrow[col]
            r["xi_h"] = wrow.get(f"xi_h_q{qs}", np.nan)
            r["D_sandbox"] = wrow.get(f"D_sandbox_q{qs}", np.nan)
            r["D_sandbox_excd"] = wrow.get(f"D_sandbox_excd_q{qs}", np.nan)
            r["K"] = (0.0 if wrow["C1"] == 0
                      else float(K_analytic(q, wrow["C1"], wrow["alpha"])))
            rows.append(r)

    df = pd.DataFrame(rows)
    id_cols = ["case", "threshold_tag", "q"]
    other = [c for c in df.columns if c not in id_cols]
    return df[id_cols + other]


# ---------------------------------------------------------------------------
# Regression scoring
# ---------------------------------------------------------------------------

def _score(X, y, groups=None):
    """OLS fit with R², adjusted R², LOO R².

    If `groups` is None, LOO is leave-one-row-out via the hat-matrix shortcut.
    If `groups` is an integer array, LOO is leave-one-group-out (one refit per
    unique group), which is the honest test when rows are pooled within
    groups (e.g. q-pooled mode where each case contributes 6 rows).
    """
    n, p_plus_1 = X.shape
    p = p_plus_1 - 1
    if n < p + 2:
        return None
    try:
        Xpinv = np.linalg.pinv(X)
    except np.linalg.LinAlgError:
        return None
    beta = Xpinv @ y
    y_pred = X @ beta
    resid = y - y_pred
    ss_res = float(np.sum(resid ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    if ss_tot == 0:
        return None
    r2 = 1.0 - ss_res / ss_tot

    if groups is None:
        # Adjusted R² uses raw n.
        adj_r2 = 1.0 - (1.0 - r2) * (n - 1) / (n - p - 1)
        # LOO-row via leverages.
        Hh = X @ Xpinv
        h_ii = np.diag(Hh)
        denom = 1.0 - h_ii
        if np.any(denom <= 1e-10):
            loo_r2 = np.nan
        else:
            loo_resid = resid / denom
            ss_loo = float(np.sum(loo_resid ** 2))
            loo_r2 = 1.0 - ss_loo / ss_tot
    else:
        # Effective sample size for adj R² = number of unique groups, since
        # rows within a group are not independent.
        unique_groups, group_idx = np.unique(groups, return_inverse=True)
        n_groups = len(unique_groups)
        if n_groups < p + 2:
            adj_r2 = np.nan
        else:
            adj_r2 = 1.0 - (1.0 - r2) * (n_groups - 1) / (n_groups - p - 1)
        # Leave-one-group-out: refit excluding each group, predict held-out.
        loo_preds = np.empty(n)
        loo_preds.fill(np.nan)
        ok = True
        for g in range(n_groups):
            keep = group_idx != g
            if keep.sum() < p + 1:
                ok = False
                break
            try:
                bg, *_ = np.linalg.lstsq(X[keep], y[keep], rcond=None)
            except np.linalg.LinAlgError:
                ok = False
                break
            held = ~keep
            loo_preds[held] = X[held] @ bg
        if not ok or not np.all(np.isfinite(loo_preds)):
            loo_r2 = np.nan
        else:
            ss_loo = float(np.sum((y - loo_preds) ** 2))
            loo_r2 = 1.0 - ss_loo / ss_tot
    return {
        "n": int(n),
        "r2": float(r2),
        "adj_r2": float(adj_r2),
        "loo_r2": float(loo_r2),
        "coef": [float(c) for c in beta],
    }


def _design_features(form, cols, df):
    """Returns (feature_arrays, y_arr, target_transform_label) or None if
    a positivity precondition for log forms fails.

    Each feature_array entry is the column to put into the design matrix
    (before adding the intercept)."""
    target = cols[0]
    y_raw = df[target].values.astype(float)

    if form == "linear1":
        x = df[cols[1]].values.astype(float)
        mask = np.isfinite(y_raw) & np.isfinite(x)
        if mask.sum() < MIN_ROWS:
            return None
        return [x[mask]], y_raw[mask], mask, "y"
    if form == "linear2":
        a = df[cols[1]].values.astype(float)
        b = df[cols[2]].values.astype(float)
        mask = np.isfinite(y_raw) & np.isfinite(a) & np.isfinite(b)
        if mask.sum() < MIN_ROWS:
            return None
        return [a[mask], b[mask]], y_raw[mask], mask, "y"
    if form == "product":
        a = df[cols[1]].values.astype(float)
        b = df[cols[2]].values.astype(float)
        mask = np.isfinite(y_raw) & np.isfinite(a) & np.isfinite(b)
        if mask.sum() < MIN_ROWS:
            return None
        return [a[mask] * b[mask]], y_raw[mask], mask, "y"
    raise ValueError(f"Unknown form {form!r}")


FORM_DESCRIPTORS = {
    "linear1":  ("a = x1·b + x2",        ["b"]),
    "linear2":  ("a = x1·b + x2·c + x3", ["b", "c"]),
    "product":  ("a = x1·(b·c) + x2",    ["b", "c"]),
}


def search(df, exponent_cols, verbose=True,
           require_q_indexed=None, group_col=None):
    """Run the full regression search. Returns a DataFrame of results.

    `require_q_indexed`: if a set/list of column names, only run regressions
        where the target or at least one predictor is in this set. Used in
        q-pooled mode to skip regressions that don't actually depend on q.
    `group_col`: if a column name, LOO is leave-one-group-out (group given
        by df[group_col]) and adj R² uses the group count instead of row
        count. Used in q-pooled mode with group_col="case".
    """
    results = []
    q_set = set(require_q_indexed) if require_q_indexed else None
    if group_col is not None:
        groups_full = df[group_col].values
    else:
        groups_full = None

    def _has_q(target, preds):
        if q_set is None:
            return True
        if target in q_set:
            return True
        return any(p in q_set for p in preds)

    def _record(target, form, predictors, fit, transform):
        if fit is None:
            return
        coef = fit["coef"]
        results.append({
            "target": target,
            "form": form,
            "form_str": FORM_DESCRIPTORS[form][0],
            "transform": transform,
            "predictors": ",".join(predictors),
            "n_predictors": len(predictors),
            "r2": fit["r2"],
            "adj_r2": fit["adj_r2"],
            "loo_r2": fit["loo_r2"],
            "n": fit["n"],
            "coef": ",".join(f"{c:.5g}" for c in coef),
            "target_family": family_of(target),
            "predictor_families": ",".join(family_of(p) for p in predictors),
            "within_family": any(family_of(p) == family_of(target)
                                  for p in predictors),
        })

    for ti, target in enumerate(exponent_cols):
        if verbose:
            print(f"  [{ti + 1}/{len(exponent_cols)}] target = {target}",
                  flush=True)
        for pred in exponent_cols:
            if pred == target:
                continue
            if not _has_q(target, [pred]):
                continue
            got = _design_features("linear1", [target, pred], df)
            if got is None:
                continue
            feats, y, mask, transform = got
            X = np.column_stack(feats + [np.ones(len(y))])
            groups = groups_full[mask] if groups_full is not None else None
            fit = _score(X, y, groups=groups)
            _record(target, "linear1", [pred], fit, transform)

        for pred_a, pred_b in itertools.combinations(exponent_cols, 2):
            if pred_a == target or pred_b == target:
                continue
            if not _has_q(target, [pred_a, pred_b]):
                continue
            for form in ("linear2", "product"):
                got = _design_features(form, [target, pred_a, pred_b], df)
                if got is None:
                    continue
                feats, y, mask, transform = got
                X = np.column_stack(feats + [np.ones(len(y))])
                groups = (groups_full[mask] if groups_full is not None
                          else None)
                fit = _score(X, y, groups=groups)
                _record(target, form, [pred_a, pred_b], fit, transform)

    res_df = pd.DataFrame(results)
    return res_df


# ---------------------------------------------------------------------------
# Invariant search — find combinations of variables that are near-constant
# ---------------------------------------------------------------------------

# Each entry: (label, exponent_tuple, requires_positive_for_division)
# Exponent tuples are (e1, e2[, e3]) with e_i ∈ {+1, -1}. We only enumerate
# patterns that aren't redundant under overall reciprocal (which inverts the
# combination but leaves the CV unchanged).
INVARIANT_2VAR = [
    ((1, 1),  "a*b"),       # a·b   (product)
    ((1, -1), "a/b"),       # a/b   (ratio)
]
INVARIANT_3VAR = [
    ((1, 1, 1),   "a*b*c"),
    ((1, 1, -1),  "a*b/c"),
    ((1, -1, 1),  "a*c/b"),
    ((-1, 1, 1),  "b*c/a"),
]


def _combine(values_list, signs):
    """Compute the product of `values_list[i] ** signs[i]`. Returns NaN where
    any divisor is zero or NaN."""
    out = np.ones_like(values_list[0], dtype=float)
    for vals, s in zip(values_list, signs):
        if s == 1:
            out = out * vals
        else:
            with np.errstate(divide="ignore", invalid="ignore"):
                out = out / vals
            out[~np.isfinite(out)] = np.nan
    return out


def _invariance_stats(values):
    """Coefficient of variation and mean for a 1-D array, ignoring NaN."""
    v = np.asarray(values, dtype=float)
    v = v[np.isfinite(v)]
    if len(v) < MIN_ROWS:
        return None
    m = float(np.mean(v))
    if abs(m) < 1e-12:
        return None
    s = float(np.std(v, ddof=1))
    return {"cv": s / abs(m), "mean": m, "std": s, "n": int(len(v))}


def search_invariants(df, exponent_cols, group_col=None, verbose=True):
    """Test, for every pair and triple of variables, whether each candidate
    sign combination of their product/ratio is near-constant across rows.

    If `group_col` is given, CV is computed on the per-group MEAN of the
    combination — i.e. asks "is the combination near-constant across cases?"
    rather than "...across all (case, q) rows?" Each case then contributes
    one value to the statistic.
    """
    rows = []
    if group_col is not None:
        group_arr = df[group_col].values
        unique_groups = np.unique(group_arr)
    else:
        group_arr = None
        unique_groups = None

    def _reduce_by_group(values):
        if group_arr is None:
            return values
        out = []
        for g in unique_groups:
            mask = group_arr == g
            sub = values[mask]
            sub = sub[np.isfinite(sub)]
            if len(sub):
                out.append(float(np.mean(sub)))
        return np.asarray(out, dtype=float)

    def _record(vars_list, signs, label):
        arrs = [df[v].values.astype(float) for v in vars_list]
        combo = _combine(arrs, signs)
        combo = _reduce_by_group(combo)
        st = _invariance_stats(combo)
        if st is None:
            return
        # Family signature for filtering
        fams = sorted({family_of(v) for v in vars_list})
        rows.append({
            "vars": ",".join(vars_list),
            "signs": ",".join(str(s) for s in signs),
            "form": label,
            "n_vars": len(vars_list),
            "n": st["n"],
            "mean": st["mean"],
            "std": st["std"],
            "cv": st["cv"],
            "families": ",".join(family_of(v) for v in vars_list),
            "single_family": len(fams) == 1,
        })

    pair_iter = list(itertools.combinations(exponent_cols, 2))
    if verbose:
        print(f"  scanning {len(pair_iter)} pairs...", flush=True)
    for a, b in pair_iter:
        for signs, label in INVARIANT_2VAR:
            _record([a, b], signs, label)

    trip_iter = list(itertools.combinations(exponent_cols, 3))
    if verbose:
        print(f"  scanning {len(trip_iter)} triples...", flush=True)
    for a, b, c in trip_iter:
        for signs, label in INVARIANT_3VAR:
            _record([a, b, c], signs, label)

    res = pd.DataFrame(rows).sort_values("cv").reset_index(drop=True)
    return res


# ---------------------------------------------------------------------------
# Plotting top candidates
# ---------------------------------------------------------------------------

def _predict_from_row(row, df):
    """Reconstruct predicted target values for one result row."""
    target = row["target"]
    form = row["form"]
    preds = row["predictors"].split(",")
    coef = [float(c) for c in row["coef"].split(",")]
    cols = [target] + preds
    got = _design_features(form, cols, df)
    if got is None:
        return None
    feats, y, mask, transform = got
    X = np.column_stack(feats + [np.ones(len(y))])
    y_pred = X @ np.array(coef)
    return mask, y, y_pred, transform


def plot_candidate(row, df, outpath):
    """Two-panel (9, 4) plot of a regression candidate.

    Left: y_observed vs y_predicted (1:1 line); right: residual vs predicted.
    Points are colored by the theoretical (input) H of each row so the user
    can see whether residuals cluster by H.
    """
    got = _predict_from_row(row, df)
    if got is None:
        return
    mask, y, y_pred, transform = got
    resid = y - y_pred
    H_vals = df["H"].values[mask]

    # Normalize H to [0, 1] using the full panel range (H ∈ {0, 0.3, 0.5,
    # 0.7, 1}); using a fixed 0..1 norm keeps colors comparable across plots.
    norm = plt.Normalize(vmin=0.0, vmax=1.0)

    fig, axes = plt.subplots(1, 2, figsize=(9, 4))

    ax = axes[0]
    sc = ax.scatter(y_pred, y, c=H_vals, cmap=palette_cmap, norm=norm,
                    s=20, edgecolor="none")
    lo = float(min(y.min(), y_pred.min()))
    hi = float(max(y.max(), y_pred.max()))
    pad = 0.05 * (hi - lo if hi > lo else 1.0)
    ax.plot([lo - pad, hi + pad], [lo - pad, hi + pad], "--",
            color="0.4", linewidth=1, alpha=0.7)
    ax.set_xlabel(f"Predicted {transform}", fontsize=11)
    ax.set_ylabel(f"Observed {transform}", fontsize=11)

    ax = axes[1]
    ax.scatter(y_pred, resid, c=H_vals, cmap=palette_cmap, norm=norm,
               s=20, edgecolor="none")
    ax.axhline(0, color="0.4", linewidth=1, linestyle="--", alpha=0.7)
    ax.set_xlabel(f"Predicted {transform}", fontsize=11)
    ax.set_ylabel(f"Residual ({transform})", fontsize=11)

    for ax in axes:
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(direction="in", labelsize=9)

    # Colorbar to the right of the right panel.
    cbar = fig.colorbar(sc, ax=axes[1], pad=0.02, shrink=0.85)
    cbar.set_label("H (input)", fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    # Annotate: form, fit, R²
    coef = [float(c) for c in row["coef"].split(",")]
    preds = row["predictors"].split(",")
    eqn = _fit_equation(row["form"], row["target"], preds, coef)
    info = (f"{eqn}\nR² = {row['r2']:.4f}   adj R² = {row['adj_r2']:.4f}   "
            f"LOO R² = {row['loo_r2']:.4f}   N = {row['n']}")
    fig.text(0.5, -0.02, info, ha="center", va="top",
             fontsize=9, color="0.2")

    fig.tight_layout()
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    fig.savefig(outpath, dpi=400, bbox_inches="tight", transparent=False)
    plt.close(fig)


def plot_invariant(row, df, outpath, group_col=None):
    """Two-panel (9, 4) plot of an invariant candidate.

    Left: combination value plotted per row (or per group, if grouped),
    points colored by input H, dashed line at the mean.
    Right: histogram of the combination value, with mean and ±1σ markers.
    """
    vars_list = row["vars"].split(",")
    signs = [int(s) for s in row["signs"].split(",")]
    arrs = [df[v].values.astype(float) for v in vars_list]
    combo = _combine(arrs, signs)
    H_vals = df["H"].values.astype(float)

    if group_col is not None:
        groups = df[group_col].values
        ug = np.unique(groups)
        combo_g = np.full(len(ug), np.nan)
        H_g = np.full(len(ug), np.nan)
        for i, g in enumerate(ug):
            mask = groups == g
            sub = combo[mask]
            sub = sub[np.isfinite(sub)]
            if len(sub):
                combo_g[i] = sub.mean()
                H_g[i] = H_vals[mask][0]
        x = np.arange(len(ug))
        y = combo_g
        c = H_g
    else:
        valid = np.isfinite(combo)
        x = np.arange(valid.sum())
        y = combo[valid]
        c = H_vals[valid]

    mean = float(np.nanmean(y))
    std = float(np.nanstd(y, ddof=1)) if np.sum(np.isfinite(y)) > 1 else 0.0

    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    norm = plt.Normalize(vmin=0.0, vmax=1.0)

    ax = axes[0]
    sc = ax.scatter(x, y, c=c, cmap=palette_cmap, norm=norm,
                    s=20, edgecolor="none")
    ax.axhline(mean, color="0.4", linewidth=1, linestyle="--", alpha=0.7)
    ax.set_xlabel("Case index", fontsize=11)
    ax.set_ylabel(_invariant_expression(vars_list, signs), fontsize=11)

    ax = axes[1]
    y_finite = y[np.isfinite(y)]
    ax.hist(y_finite, bins=min(20, max(5, len(y_finite) // 3)),
            color=PALETTE["blue"], edgecolor="white", linewidth=0.5)
    ax.axvline(mean, color="0.4", linewidth=1, linestyle="--", alpha=0.7)
    ax.set_xlabel(_invariant_expression(vars_list, signs), fontsize=11)
    ax.set_ylabel("Count", fontsize=11)

    for ax in axes:
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        ax.tick_params(direction="in", labelsize=9)

    cbar = fig.colorbar(sc, ax=axes[0], pad=0.02, shrink=0.85)
    cbar.set_label("H (input)", fontsize=9)
    cbar.ax.tick_params(labelsize=8)

    info = (f"{_invariant_expression(vars_list, signs)} ≈ {mean:.4g}   "
            f"std = {std:.4g}   CV = {row['cv']:.4f}   N = {row['n']}")
    fig.text(0.5, -0.02, info, ha="center", va="top",
             fontsize=9, color="0.2")

    fig.tight_layout()
    os.makedirs(os.path.dirname(outpath), exist_ok=True)
    fig.savefig(outpath, dpi=400, bbox_inches="tight", transparent=False)
    plt.close(fig)


def _invariant_expression(vars_list, signs):
    """Pretty-print the combination as e.g. 'a·b/c'."""
    num, den = [], []
    for v, s in zip(vars_list, signs):
        (num if s > 0 else den).append(v)
    num_str = "·".join(num) if num else "1"
    if den:
        return f"{num_str} / ({'·'.join(den)})"
    return num_str


def _fmt_coef(c):
    if c >= 0:
        return f"+{c:.4g}"
    return f"−{abs(c):.4g}"


def _fit_equation(form, target, preds, coef):
    if form == "linear1":
        return f"{target} = {coef[0]:.4g}·{preds[0]} {_fmt_coef(coef[1])}"
    if form == "linear2":
        return (f"{target} = {coef[0]:.4g}·{preds[0]} "
                f"{_fmt_coef(coef[1])}·{preds[1]} {_fmt_coef(coef[2])}")
    if form == "product":
        return (f"{target} = {coef[0]:.4g}·({preds[0]}·{preds[1]}) "
                f"{_fmt_coef(coef[1])}")
    return form


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("--threshold-mode", choices=["canonical", "pooled"],
                   default="canonical",
                   help="Which threshold rows to include in the regression.")
    p.add_argument("--q-mode", choices=["separate", "pooled"],
                   default="separate",
                   help="separate: each (quantity, q) is its own column. "
                        "pooled: rows are (case, q); the four q-indexed "
                        "quantities collapse into one column each; q is a "
                        "feature.")
    p.add_argument("--top-k", type=int, default=30,
                   help="Number of top candidates to plot per category.")
    p.add_argument("--no-plots", action="store_true",
                   help="Skip plotting; only emit CSVs.")
    args = p.parse_args()

    tag = f"{args.threshold_mode}"
    if args.q_mode == "pooled":
        tag += "_qpooled"

    print(f"Building exponent table "
          f"(threshold_mode={args.threshold_mode}, q_mode={args.q_mode})...",
          flush=True)
    if args.q_mode == "pooled":
        df = build_q_pooled_table(args.threshold_mode)
        id_cols = ("case", "threshold_tag", "q")
    else:
        df = build_table(args.threshold_mode)
        id_cols = ("case", "threshold_tag")

    exponent_cols = [c for c in df.columns if c not in id_cols]
    if args.q_mode == "pooled":
        # q itself IS a feature/target — keep it in exponent_cols.
        if "q" not in exponent_cols:
            exponent_cols.insert(0, "q")
    print(f"  rows: {len(df)}   exponent columns: {len(exponent_cols)}",
          flush=True)

    os.makedirs(TABLES_DIR, exist_ok=True)
    write_table_binary(df, f"exponents_{tag}", TABLES_DIR)
    print(f"  wrote {TABLES_DIR}/exponents_{tag}.bin (+ .json)", flush=True)

    df_search = df.copy()

    if args.q_mode == "pooled":
        # Restrict to regressions involving at least one q-indexed column;
        # use leave-one-CASE-out LOO and group-count-based adj R².
        q_indexed = {"q", "K", "xi_h", "D_sandbox", "D_sandbox_excd"}
        print(f"  q-pooled: restricting to regressions involving "
              f"{sorted(q_indexed)}; LOO is leave-one-case-out",
              flush=True)
        print("Running regression search...", flush=True)
        res = search(df_search, exponent_cols, verbose=True,
                     require_q_indexed=q_indexed, group_col="case")
    else:
        print("Running regression search...", flush=True)
        res = search(df_search, exponent_cols, verbose=True)
    print(f"  total regressions: {len(res)}", flush=True)

    res_sorted = res.sort_values(
        ["adj_r2", "loo_r2"], ascending=False,
    ).reset_index(drop=True)
    write_table_binary(_expand_coef(res_sorted), f"regressions_{tag}",
                       TABLES_DIR)
    print(f"  wrote {TABLES_DIR}/regressions_{tag}.bin (+ .json)", flush=True)

    cross = res_sorted[~res_sorted["within_family"]].reset_index(drop=True)
    write_table_binary(_expand_coef(cross.head(200)),
                       f"top_cross_family_{tag}", TABLES_DIR)
    print(f"  wrote {TABLES_DIR}/top_cross_family_{tag}.bin (+ .json)",
          flush=True)

    write_table_binary(_expand_coef(res_sorted.head(200)),
                       f"top_any_{tag}", TABLES_DIR)
    print(f"  wrote {TABLES_DIR}/top_any_{tag}.bin (+ .json)", flush=True)

    print("\nTop cross-family candidates (by adj R²):", flush=True)
    cols_to_show = ["target", "form_str", "predictors", "n", "r2",
                    "adj_r2", "loo_r2", "coef"]
    print(cross[cols_to_show].head(args.top_k).to_string(index=False),
          flush=True)

    if not args.no_plots:
        out_dir = os.path.join(FIGURES_DIR, tag)
        os.makedirs(out_dir, exist_ok=True)
        print(f"\nPlotting top {args.top_k} cross-family candidates "
              f"to {out_dir}/ ...", flush=True)
        for i, row in cross.head(args.top_k).iterrows():
            tgt = row["target"]
            preds = row["predictors"].replace(",", "_")
            fname = (f"{i:03d}_{tgt}__{row['form']}__{preds}.png"
                     .replace("/", "_"))
            plot_candidate(row, df_search, os.path.join(out_dir, fname))
        print("  done.", flush=True)

    # ----------------------------------------------------------------------
    # Invariant search — products/ratios of pairs and triples that are
    # near-constant across the parameter sweep. Different question than the
    # regression search: no target variable, just "is this combination
    # invariant?"
    # ----------------------------------------------------------------------
    print("\nRunning invariant search...", flush=True)
    inv_group_col = "case" if args.q_mode == "pooled" else None
    inv_df = search_invariants(df_search, exponent_cols,
                                group_col=inv_group_col, verbose=True)
    print(f"  total invariants: {len(inv_df)}", flush=True)

    # Tag invariants whose variables are all within one of these "trivial"
    # family-sets. {renyi, renyi_excd} → all proxies for 2-H on fBm. {input,
    # K} → analytic K(C1, α) relation, a tautology.
    trivial_family_groups = [
        {"renyi", "renyi_excd"},
        {"input", "K"},
    ]
    def _is_trivial(fams_str):
        fams = set(fams_str.split(","))
        return any(fams.issubset(g) for g in trivial_family_groups)
    inv_df["trivial"] = inv_df["families"].apply(_is_trivial)

    write_table_binary(inv_df, f"invariants_{tag}", TABLES_DIR)
    print(f"  wrote {TABLES_DIR}/invariants_{tag}.bin (+ .json)", flush=True)

    inv_nontrivial = inv_df[~inv_df["trivial"]].reset_index(drop=True)
    write_table_binary(inv_nontrivial.head(200),
                       f"top_nontrivial_invariants_{tag}", TABLES_DIR)
    print(f"  wrote {TABLES_DIR}/top_nontrivial_invariants_{tag}.bin "
          f"(+ .json)", flush=True)

    print("\nTop nontrivial invariants (by CV):", flush=True)
    cols_to_show = ["vars", "form", "n", "mean", "cv", "families"]
    print(inv_nontrivial[cols_to_show].head(args.top_k).to_string(index=False),
          flush=True)

    if not args.no_plots:
        inv_out_dir = os.path.join(FIGURES_DIR, f"{tag}_invariants")
        os.makedirs(inv_out_dir, exist_ok=True)
        print(f"\nPlotting top {args.top_k} nontrivial invariants to "
              f"{inv_out_dir}/ ...", flush=True)
        for i, row in inv_nontrivial.head(args.top_k).iterrows():
            vs = row["vars"].replace(",", "_")
            fname = f"{i:03d}_{row['form'].replace('/', '_div_')}__{vs}.png"
            plot_invariant(row, df_search,
                            os.path.join(inv_out_dir, fname),
                            group_col=inv_group_col)
        print("  done.", flush=True)


if __name__ == "__main__":
    main()
