"""Bootstrap-vs-regression uncertainty plots for the bootstrap_exponents output.

For each of the three 1024-realization cases, compute the standard
deviation of 32 bootstrap exponents at each n ∈ {1,...,128} and the
regression-returned standard error from a linear fit to the
non-bootstrapped first-n aggregate. Plot std vs n (log-x, linear-y)
and show that the regression error systematically under-estimates
the true sampling spread.

Exponents (all fit via middle-25% of log-x range, per the blog post):
    - area size-distribution exponent  (slope of log10(non-truncated
      bin counts) vs log10(area))
    - order-1 Haar Hurst H              (slope of log10(haar) vs log10(lag))
    - q=2 sandbox Rényi D_2             (slope of log10(Z_2(r)) vs log10(r);
                                         q=2 ⇒ slope/(q-1) = slope)

Output figures (saved to figures/bootstrap_uncertainty/)
--------------------------------------------------------
- all_cases_{area,hurst,renyi}.png            (3 plots, 6 lines each)
- {area,hurst,renyi}_{case}.png               (9 plots, 2 lines each)
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

CASES = [
    "H0.3_C10",
    "H0.3_alpha1.8_C10.05",
    "H0.3_alpha2_C10.05",
]
HEADLINE_CASE = "H0.3_C10"

BOOTSTRAP_DIR = "analysis-results/bootstrapping/4096"
FIGURES_DIR = "figures/bootstrap_uncertainty"

from colors import ROLE
CASE_COLORS = {
    "H0.3_C10":              ROLE["H0.3_C10"],
    "H0.3_alpha1.8_C10.05":  ROLE["H0.3_alpha1.8_C10.05"],
    "H0.3_alpha2_C10.05":    ROLE["H0.3_alpha2_C10.05"],
}
CASE_LABELS = {
    "H0.3_C10":              "fBm",
    "H0.3_alpha1.8_C10.05":  r"FIF $\alpha=1.8$",
    "H0.3_alpha2_C10.05":    r"FIF $\alpha=2$",
}

EXPONENTS = ("area", "hurst", "renyi")
EXPONENT_LABELS = {
    "area": "area size-dist exponent",
    "hurst": r"order-1 Haar $H$",
    "renyi": r"sandbox Rényi $D_2$",
}


# ---------------------------------------------------------------------------
# Slope fit (middle 25% of log-x range, NaN-safe)
# ---------------------------------------------------------------------------

def fit_slope_middle25(log_x, log_y):
    """Linear fit on the middle 25% of log_x range. Returns (slope, slope_err)."""
    log_x = np.asarray(log_x, dtype=np.float64)
    log_y = np.asarray(log_y, dtype=np.float64)
    mask = np.isfinite(log_x) & np.isfinite(log_y)
    if mask.sum() < 3:
        return np.nan, np.nan
    lx, ly = log_x[mask], log_y[mask]
    lo, hi = lx.min(), lx.max()
    c = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo) * 0.25
    inner = (lx >= c - half) & (lx <= c + half)
    if inner.sum() < 3:
        return np.nan, np.nan
    coeffs, cov = np.polyfit(lx[inner], ly[inner], 1, cov=True)
    return float(coeffs[0]), float(np.sqrt(cov[0, 0]))


# ---------------------------------------------------------------------------
# Exponents
# ---------------------------------------------------------------------------

def area_exponent(area_x_log10, good_counts):
    """Slope of log10(counts) vs log10(area), middle 25%."""
    log_y = np.log10(np.where(good_counts > 0, good_counts, np.nan))
    return fit_slope_middle25(area_x_log10, log_y)


def hurst_exponent(haar_x, haar_y):
    log_x = np.log10(np.asarray(haar_x, dtype=float))
    log_y = np.log10(np.where(haar_y > 0, haar_y, np.nan))
    return fit_slope_middle25(log_x, log_y)


def renyi_dim_q2(renyi_x, Z):
    """For q=2, slope of log10(Z) vs log10(r) is D_2 directly (since q-1=1)."""
    log_x = np.log10(np.asarray(renyi_x, dtype=float))
    log_y = np.log10(np.where(Z > 0, Z, np.nan))
    return fit_slope_middle25(log_x, log_y)


# ---------------------------------------------------------------------------
# Per-case computation
# ---------------------------------------------------------------------------

def compute_case(case):
    """Return dict of arrays keyed by exponent: {'boot_std', 'reg_err'} per n."""
    path = os.path.join(BOOTSTRAP_DIR, f"{case}.nc")
    with xr.open_dataset(path) as ds:
        n_values = ds["n"].values
        n_replicates = ds.sizes["replicate"]

        area_x_log10 = ds["size_dist_area_x"].values
        haar_x = ds["haar_x"].values
        renyi_x = ds["sandbox_renyi_x"].values

        boot_area_good = ds["boot_size_dist_area_good"].values  # (n, rep, bin)
        boot_haar = ds["boot_haar"].values
        boot_renyi = ds["boot_sandbox_renyi_q2"].values

        nb_area_good = ds["nonboot_size_dist_area_good"].values  # (n, bin)
        nb_haar = ds["nonboot_haar"].values
        nb_renyi = ds["nonboot_sandbox_renyi_q2"].values

    out = {e: {"boot_mean": np.full(len(n_values), np.nan),
               "boot_std": np.full(len(n_values), np.nan),
               "nonboot": np.full(len(n_values), np.nan),
               "reg_err": np.full(len(n_values), np.nan)}
           for e in EXPONENTS}

    for i in range(len(n_values)):
        # bootstrap: 32 replicates → mean and std of 32 fitted exponents
        boot_exps = {e: np.full(n_replicates, np.nan) for e in EXPONENTS}
        for r in range(n_replicates):
            boot_exps["area"][r], _ = area_exponent(
                area_x_log10, boot_area_good[i, r],
            )
            boot_exps["hurst"][r], _ = hurst_exponent(haar_x, boot_haar[i, r])
            boot_exps["renyi"][r], _ = renyi_dim_q2(renyi_x, boot_renyi[i, r])

        # non-bootstrap: exponent + regression error from middle-25% fit on
        # first-n aggregate
        nb_fits = {
            "area": area_exponent(area_x_log10, nb_area_good[i]),
            "hurst": hurst_exponent(haar_x, nb_haar[i]),
            "renyi": renyi_dim_q2(renyi_x, nb_renyi[i]),
        }

        for e in EXPONENTS:
            out[e]["boot_mean"][i] = np.nanmean(boot_exps[e])
            out[e]["boot_std"][i] = np.nanstd(boot_exps[e], ddof=1)
            out[e]["nonboot"][i] = nb_fits[e][0]
            out[e]["reg_err"][i] = nb_fits[e][1]

    return n_values, out


def print_case_table(case, n_values, results):
    print(f"\n=== {case} ===")
    header = f"{'n':>4}  " + "  ".join(
        f"{EXPONENT_LABELS[e]:>30s}" for e in EXPONENTS
    )
    print(header)
    sub = f"{'':>4}  " + "  ".join(
        f"{'boot_mean ± std':>14s} {'nonboot ± σ':>14s}" for _ in EXPONENTS
    )
    print(sub)
    for i, n in enumerate(n_values):
        cells = []
        for e in EXPONENTS:
            bm = results[e]["boot_mean"][i]
            bs = results[e]["boot_std"][i]
            nb = results[e]["nonboot"][i]
            re = results[e]["reg_err"][i]
            cells.append(f"{bm:7.4f} ± {bs:6.4f} {nb:7.4f} ± {re:6.4f}")
        print(f"{int(n):>4}  " + "  ".join(cells))


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def _style_axes(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(direction="in", labelsize=9)
    ax.set_xscale("log")
    ax.set_xlabel(r"Number of realizations $n$", fontsize=11)
    ax.set_ylabel("Exponent error", fontsize=11)


def plot_single(exponent, case, n_values, results, out_path):
    """Single case × single exponent: 2 lines (Bootstrap + Regression)."""
    fig, ax = plt.subplots(figsize=(5, 4))
    color = CASE_COLORS[case]
    boot = results[exponent]["boot_std"]
    reg = results[exponent]["reg_err"]
    ax.plot(n_values, boot, "o-", color=color, lw=1.5, ms=4, label="Bootstrap")
    ax.plot(n_values, reg, "s--", color=color, lw=1, ms=4, alpha=0.7,
            label="Regression")
    _style_axes(ax)
    ax.legend(frameon=False, fontsize=9)
    fig.savefig(out_path, dpi=400, bbox_inches="tight", transparent=False)
    plt.close(fig)


def plot_all_cases(exponent, cases_results, out_path):
    """One exponent × all 3 cases: 6 lines. Bootstrap solid, Regression dashed.

    Cases distinguished by colour; a secondary legend annotates the colours.
    """
    fig, ax = plt.subplots(figsize=(5, 4))
    for case in CASES:
        n_values, results = cases_results[case]
        color = CASE_COLORS[case]
        boot = results[exponent]["boot_std"]
        reg = results[exponent]["reg_err"]
        ax.plot(n_values, boot, "o-", color=color, lw=1.5, ms=4)
        ax.plot(n_values, reg, "s--", color=color, lw=1, ms=4, alpha=0.7)
    _style_axes(ax)

    style_handles = [
        plt.Line2D([], [], color="gray", linestyle="-", linewidth=1.5,
                   marker="o", markersize=4, label="Bootstrap"),
        plt.Line2D([], [], color="gray", linestyle="--", linewidth=1,
                   marker="s", markersize=4, alpha=0.7, label="Regression"),
    ]
    case_handles = [
        plt.Line2D([], [], color=CASE_COLORS[c], linewidth=2,
                   label=CASE_LABELS[c])
        for c in CASES
    ]
    leg_style = ax.legend(handles=style_handles, frameon=False, fontsize=9,
                          loc="upper right")
    ax.legend(handles=case_handles, frameon=False, fontsize=9,
              loc="center right")
    ax.add_artist(leg_style)

    fig.savefig(out_path, dpi=400, bbox_inches="tight", transparent=False)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    os.makedirs(FIGURES_DIR, exist_ok=True)

    cases_results = {}
    for case in CASES:
        print(f"computing {case}...", flush=True)
        n_values, results = compute_case(case)
        cases_results[case] = (n_values, results)
        print_case_table(case, n_values, results)

    # Per-exponent, all cases overlaid (3 plots, 6 lines each)
    for e in EXPONENTS:
        plot_all_cases(
            e, cases_results,
            os.path.join(FIGURES_DIR, f"all_cases_{e}.png"),
        )

    # Per-case × per-exponent singles (9 plots, 2 lines each)
    for case in CASES:
        n_values, results = cases_results[case]
        for e in EXPONENTS:
            plot_single(
                e, case, n_values, results,
                os.path.join(FIGURES_DIR, f"{e}_{case}.png"),
            )

    print("Done.")


if __name__ == "__main__":
    main()
