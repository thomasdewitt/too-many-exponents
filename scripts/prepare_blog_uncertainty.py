"""Precompute summary curves for the two statistical-uncertainty plots
in the blog post.

Outputs (written to site/too-many-exponents-assets/blog_data/):
- bootstrap_uncertainty.json:
    Bootstrap-vs-regression std of each exponent vs sample size n, for
    the three 1024-realization 4096^2 cases. Same fits as
    plot_bootstrap_uncertainty.py (middle 25% of log-x range).
- finite_size_convergence.json:
    Per-chunk empirical exponent (mean ± std across 10 chunks) for
    three exponents on H=0.5 fBm fields at grid sizes 256..16384.
    Same middle-25% fit. Total-pixel budget is held constant across
    grid sizes by the upstream data-generation script.
"""

import json
import os

import numpy as np
import xarray as xr

BLOG_DATA_DIR = "site/too-many-exponents-assets/blog_data"
BOOT_DIR = "analysis-results/bootstrapping/4096"
FS_DIR = "analysis-results/finite_size"

BOOT_CASES = ["H0.3_C10", "H0.3_alpha1.8_C10.05", "H0.3_alpha2_C10.05"]
BOOT_EXPONENTS = ["area", "hurst", "renyi"]
FS_SIZES = [256, 512, 1024, 2048, 4096, 8192, 16384]
FS_EXPONENTS = ["area", "structure_function", "renyi"]


# ---------------------------------------------------------------------------
# Fit: linear regression on the middle 25% of log-x range (NaN-safe).
# Same routine the plot_bootstrap_uncertainty.py matplotlib script uses.
# ---------------------------------------------------------------------------

def fit_slope_middle25(log_x, log_y):
    """Linear fit on the middle 25% of log_x range. Returns (slope, err)."""
    log_x = np.asarray(log_x, dtype=np.float64)
    log_y = np.asarray(log_y, dtype=np.float64)
    mask = np.isfinite(log_x) & np.isfinite(log_y)
    if mask.sum() < 3:
        return float("nan"), float("nan")
    lx, ly = log_x[mask], log_y[mask]
    lo, hi = lx.min(), lx.max()
    c = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo) * 0.25
    inner = (lx >= c - half) & (lx <= c + half)
    if inner.sum() < 3:
        return float("nan"), float("nan")
    coeffs, cov = np.polyfit(lx[inner], ly[inner], 1, cov=True)
    return float(coeffs[0]), float(np.sqrt(cov[0, 0]))


def _safe_log10(y):
    return np.log10(np.where(np.asarray(y) > 0, y, np.nan))


def _fit_exponent(exp, x_log, y_raw):
    """Dispatch fit on exponent type. x_log is already log10; y_raw is raw."""
    return fit_slope_middle25(x_log, _safe_log10(y_raw))


# ---------------------------------------------------------------------------
# Bootstrap-uncertainty data prep
# ---------------------------------------------------------------------------

def prepare_bootstrap():
    """Per case × exponent × n: std of 32 bootstrap-replicate exponents and
    the regression std error from the non-bootstrap first-n aggregate."""
    out = {"cases": {}, "case_labels": {
        "H0.3_C10":              "fBm",
        "H0.3_alpha1.8_C10.05":  "FIF α=1.8",
        "H0.3_alpha2_C10.05":    "FIF α=2",
    }}
    for case in BOOT_CASES:
        with xr.open_dataset(f"{BOOT_DIR}/{case}.nc") as ds:
            n_values = [int(v) for v in ds["n"].values]
            n_reps   = ds.sizes["replicate"]

            # x coords: area is already log10; haar and renyi are raw
            area_xlog  = ds["size_dist_area_x"].values
            haar_xlog  = np.log10(ds["haar_x"].values)
            renyi_xlog = np.log10(ds["sandbox_renyi_x"].values)

            boot = {
                "area":  ds["boot_size_dist_area_good"].values,   # (n, rep, bin)
                "hurst": ds["boot_haar"].values,
                "renyi": ds["boot_sandbox_renyi_q2"].values,
            }
            nb = {
                "area":  ds["nonboot_size_dist_area_good"].values,  # (n, bin)
                "hurst": ds["nonboot_haar"].values,
                "renyi": ds["nonboot_sandbox_renyi_q2"].values,
            }

        xlog = {"area": area_xlog, "hurst": haar_xlog, "renyi": renyi_xlog}

        case_out = {"n": n_values, "exponents": {}}
        for exp in BOOT_EXPONENTS:
            boot_std, reg_err = [], []
            for i in range(len(n_values)):
                # 32 bootstrap replicates → std of fitted exponents
                slopes = np.full(n_reps, np.nan)
                for r in range(n_reps):
                    slopes[r], _ = _fit_exponent(exp, xlog[exp], boot[exp][i, r])
                boot_std.append(float(np.nanstd(slopes, ddof=1)))
                # Non-bootstrap aggregate → regression uncertainty. objscale /
                # scaleinvariance report a 95% confidence interval (2x the raw
                # polyfit standard error; see objscale.linear_regression), so
                # match that convention here for the package-uncertainty line.
                _, err = _fit_exponent(exp, xlog[exp], nb[exp][i])
                reg_err.append(float(2 * err))
            case_out["exponents"][exp] = {
                "boot_std": boot_std,
                "reg_err":  reg_err,
            }
        out["cases"][case] = case_out
    return out


# ---------------------------------------------------------------------------
# Finite-size convergence data prep
# ---------------------------------------------------------------------------

def prepare_finite_size():
    """Per grid size N × exponent: mean ± std of the empirical exponent
    across the 10 chunks at that N. Total-pixel budget is constant across
    N (each chunk = N_max^2 = 268M pixels)."""
    out = {"sizes": FS_SIZES, "exponents": {}, "H": 0.5,
           "theoretical": {
               # SF order 1 slope = H; Renyi D_2 = 2-H. The size-distribution
               # exponent for fBm cloud areas has no simple closed-form
               # value, so omit a theoretical reference for it.
               "structure_function": 0.5,
               "renyi": 1.5,
           }}
    for exp in FS_EXPONENTS:
        means, stds = [], []
        for N in FS_SIZES:
            with xr.open_dataset(f"{FS_DIR}/{N}.nc") as ds:
                if exp == "area":
                    xlog = ds["size_dist_area_x"].values  # already log10
                    chunks = ds["size_dist_area_good"].values  # (10, 50)
                elif exp == "structure_function":
                    xlog = np.log10(ds["structure_func_x"].values)
                    chunks = ds["structure_func"].values  # (10, n_lag)
                elif exp == "renyi":
                    xlog = np.log10(ds["sandbox_renyi_x"].values)
                    chunks = ds["sandbox_renyi_q2"].values  # (10, 50)
            per_chunk = []
            for k in range(chunks.shape[0]):
                slope, _ = fit_slope_middle25(xlog, _safe_log10(chunks[k]))
                if np.isfinite(slope):
                    per_chunk.append(slope)
            means.append(float(np.mean(per_chunk)) if per_chunk else float("nan"))
            stds.append(
                float(np.std(per_chunk, ddof=1))
                if len(per_chunk) > 1 else 0.0
            )
        out["exponents"][exp] = {"mean": means, "std": stds}
    return out


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    os.makedirs(BLOG_DATA_DIR, exist_ok=True)

    print("preparing bootstrap_uncertainty.json...", flush=True)
    boot = prepare_bootstrap()
    with open(f"{BLOG_DATA_DIR}/bootstrap_uncertainty.json", "w") as f:
        json.dump(boot, f, indent=2)
    print(f"  wrote {BLOG_DATA_DIR}/bootstrap_uncertainty.json")

    print("preparing finite_size_convergence.json...", flush=True)
    fs = prepare_finite_size()
    with open(f"{BLOG_DATA_DIR}/finite_size_convergence.json", "w") as f:
        json.dump(fs, f, indent=2)
    print(f"  wrote {BLOG_DATA_DIR}/finite_size_convergence.json")


if __name__ == "__main__":
    main()
