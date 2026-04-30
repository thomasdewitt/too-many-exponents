"""Bootstrap-vs-single-set sampling of scaling functions.

For each case with 1024 realizations, draw n ∈ {1, 2, 4, ..., 128} fields
with replacement, 32 replicates per n, and aggregate the scaling function.
Also compute the non-bootstrapped aggregate using the first n realizations.

Three exponents are tracked: area size distribution, order-1 Haar, and
q=2 sandbox Rényi. Bin edges are pulled from the canonical analysis-results
.nc for the case so everything lines up with the main computation.

Implementation note
-------------------
We compute per-field summaries once for all 1024 realizations and then
aggregate (summed bin counts / mean Haar SF / summed Rényi partition
function) over the bootstrap sample. For size dist and Haar the
aggregate-from-per-field is mathematically identical to calling the
ensemble function on the bootstrap sample, because:

  - size-distribution bin counts are linear across fields;
  - compute_exponents' per-field-loop Haar averages linearly.

For sandbox Rényi at q=2, Z_2(r) = Σ_i M_i(r) is a plain sum over
center points, so summing per-field partition functions reproduces
the ensemble partition function up to one wrinkle:
ensemble_sandbox_renyi_dimension subsamples sandbox centers randomly
(point_reduction_factor=100), so the cached per-field Z is one specific
random subsample. Bootstrap-with-replacement reuses that cached Z for
duplicate draws instead of drawing fresh centers, which slightly
under-estimates the true bootstrap variance for Rényi. The effect is
small at our subsampling rate and does not change the qualitative
bootstrap-vs-finite-sample comparison.

This caching saves ~32× on the largest n.
"""

import argparse
import glob
import os
import re
import time

import numpy as np
import objscale
import scaleinvariance
import xarray as xr

scaleinvariance.set_numerical_precision('float32')

SIZE = 4096
N_TOTAL = 1024
N_REPLICATES = 32
N_VALUES = np.array([2 ** k for k in range(8)], dtype=np.int64)  # 1..128

CASES_1024 = [
    "H0.3_C10",               # fBm (C1=0)
    "H0.3_alpha1.8_C10.05",   # FIF
    "H0.3_alpha2_C10.05",     # FIF
]


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def parse_case(case):
    H = float(re.search(r"H([\d.]+)", case).group(1))
    m_alpha = re.search(r"alpha([\d.]+)", case)
    alpha = float(m_alpha.group(1)) if m_alpha else None
    C1 = float(re.search(r"C1([\d.]+)", case).group(1))
    return H, alpha, C1


def canonical_threshold(C1):
    return 1.0 if C1 != 0 else 0.0


def log10_edges_from_log10_middles(mids):
    """Turn uniformly-spaced log10 bin middles into log10 bin edges."""
    step = float(mids[1] - mids[0])
    return np.concatenate([[mids[0] - step / 2], mids + step / 2])


def read_bin_coords(nc_path):
    """Load area/haar/renyi bin coords from the canonical analysis-results nc."""
    with xr.open_dataset(nc_path) as ds:
        area_x = ds["size_dist_area_x"].values.copy()
        haar_lags = ds["haar_x"].values.copy()
        renyi_r = ds["sandbox_renyi_x"].values.copy()
    return area_x, haar_lags, renyi_r


# ---------------------------------------------------------------------------
# Per-field summaries
# ---------------------------------------------------------------------------

def per_field_size_dist(binary_field, log10_edges):
    _, good, trunc, _ = objscale.finite_array_size_distribution(
        [binary_field], "area", bins=log10_edges, min_threshold=1,
    )
    return np.asarray(good, dtype=np.float64), np.asarray(trunc, dtype=np.float64)


def per_field_haar(field, haar_lags):
    _, h = scaleinvariance.haar_fluctuation(
        field, order=1, axis=0, max_sep=SIZE // 2, lags=haar_lags,
    )
    return np.asarray(h, dtype=np.float64)


def per_field_renyi(binary_field):
    """Sandbox Rényi partition function at q=2 for a single field."""
    _, _, bins, Z = objscale.ensemble_sandbox_renyi_dimension(
        [binary_field], q=2.0, minlength=2, interior_circles_only=False,
        nbins=50, point_reduction_factor=100, return_values=True,
    )
    return np.asarray(Z, dtype=np.float64).squeeze(), np.asarray(bins)


def compute_all_per_field(files, threshold, area_log10_edges, haar_lags):
    """Load each field once, compute all three summaries, cache."""
    n_area = len(area_log10_edges) - 1
    n_haar = len(haar_lags)

    area_good = np.zeros((N_TOTAL, n_area), dtype=np.float64)
    area_trunc = np.zeros((N_TOTAL, n_area), dtype=np.float64)
    haar = np.zeros((N_TOTAL, n_haar), dtype=np.float64)
    renyi = None
    renyi_r_ref = None

    t0 = time.time()
    for i, fpath in enumerate(files):
        field = np.load(fpath).astype(np.float32, copy=False)
        binary = (field > threshold).astype(np.float32)

        g, t = per_field_size_dist(binary, area_log10_edges)
        area_good[i] = g
        area_trunc[i] = t

        haar[i] = per_field_haar(field, haar_lags)

        Z, bins = per_field_renyi(binary)
        if renyi is None:
            renyi = np.zeros((N_TOTAL, len(bins)), dtype=np.float64)
            renyi_r_ref = bins
        renyi[i] = Z

        if (i + 1) % 64 == 0 or i == 0:
            dt = time.time() - t0
            eta = dt / (i + 1) * (N_TOTAL - i - 1)
            print(f"    per-field {i + 1}/{N_TOTAL}  "
                  f"({dt:.0f}s elapsed, ~{eta:.0f}s remaining)", flush=True)

    return area_good, area_trunc, haar, renyi, renyi_r_ref


# ---------------------------------------------------------------------------
# Bootstrap aggregation
# ---------------------------------------------------------------------------

def aggregate(area_good, area_trunc, haar, renyi, rng):
    """Combine per-field summaries into bootstrap + non-bootstrapped tables."""
    n_n = len(N_VALUES)
    n_area = area_good.shape[1]
    n_haar = haar.shape[1]
    n_renyi = renyi.shape[1]

    boot_ag = np.zeros((n_n, N_REPLICATES, n_area))
    boot_at = np.zeros((n_n, N_REPLICATES, n_area))
    boot_h = np.zeros((n_n, N_REPLICATES, n_haar))
    boot_r = np.zeros((n_n, N_REPLICATES, n_renyi))

    nb_ag = np.zeros((n_n, n_area))
    nb_at = np.zeros((n_n, n_area))
    nb_h = np.zeros((n_n, n_haar))
    nb_r = np.zeros((n_n, n_renyi))

    for i, n in enumerate(N_VALUES):
        n = int(n)
        for r in range(N_REPLICATES):
            idx = rng.integers(0, N_TOTAL, size=n)
            boot_ag[i, r] = area_good[idx].sum(axis=0)
            boot_at[i, r] = area_trunc[idx].sum(axis=0)
            boot_h[i, r] = haar[idx].mean(axis=0)
            boot_r[i, r] = renyi[idx].sum(axis=0)

        first = slice(0, n)
        nb_ag[i] = area_good[first].sum(axis=0)
        nb_at[i] = area_trunc[first].sum(axis=0)
        nb_h[i] = haar[first].mean(axis=0)
        nb_r[i] = renyi[first].sum(axis=0)

    return (boot_ag, boot_at, boot_h, boot_r,
            nb_ag, nb_at, nb_h, nb_r)


# ---------------------------------------------------------------------------
# Per-case driver
# ---------------------------------------------------------------------------

def process_case(case, output_dir, results_dir, bootstrap_dir, seed, case_idx):
    files = sorted(
        glob.glob(os.path.join(output_dir, str(SIZE), f"fif_{case}_*.npy"))
    )
    if len(files) < N_TOTAL:
        raise RuntimeError(
            f"[{case}] found only {len(files)} files, need {N_TOTAL}"
        )
    files = files[:N_TOTAL]

    H, alpha, C1 = parse_case(case)
    thr = canonical_threshold(C1)

    canonical_nc = os.path.join(results_dir, str(SIZE), f"{case}.nc")
    area_x_log10, haar_lags, renyi_r_canon = read_bin_coords(canonical_nc)
    area_log10_edges = log10_edges_from_log10_middles(area_x_log10)

    print(f"\n[{case}] H={H}, alpha={alpha}, C1={C1}, threshold={thr}")
    print(f"[{case}] area bins: {len(area_x_log10)}, "
          f"haar lags: {len(haar_lags)}, "
          f"rényi bins (canon): {len(renyi_r_canon)}")

    print(f"[{case}] computing per-field summaries for {N_TOTAL} fields...",
          flush=True)
    t0 = time.time()
    area_good, area_trunc, haar, renyi, renyi_r = compute_all_per_field(
        files, thr, area_log10_edges, haar_lags,
    )
    print(f"[{case}] per-field done in {time.time() - t0:.0f}s", flush=True)

    if not np.allclose(renyi_r, renyi_r_canon, rtol=1e-6, atol=0):
        print(f"[{case}] WARNING: sandbox Rényi bins differ from canonical "
              f"(max |diff|={np.abs(renyi_r - renyi_r_canon).max():.3g}); "
              f"using per-field bins in output.")

    rng = np.random.default_rng(np.random.SeedSequence([seed, case_idx]))

    print(f"[{case}] aggregating bootstrap + non-bootstrap...", flush=True)
    (boot_ag, boot_at, boot_h, boot_r,
     nb_ag, nb_at, nb_h, nb_r) = aggregate(
        area_good, area_trunc, haar, renyi, rng,
    )

    out_dir = os.path.join(bootstrap_dir, str(SIZE))
    os.makedirs(out_dir, exist_ok=True)
    out_path = os.path.join(out_dir, f"{case}.nc")

    attrs = {
        "H": H, "C1": C1, "threshold": thr,
        "grid_size": SIZE,
        "n_total_realizations": N_TOTAL,
        "n_replicates": N_REPLICATES,
        "seed": int(seed),
        "case_idx": int(case_idx),
    }
    if alpha is not None:
        attrs["alpha"] = alpha

    ds = xr.Dataset(
        data_vars={
            "boot_size_dist_area_good":
                (("n", "replicate", "size_dist_area_bin"), boot_ag),
            "boot_size_dist_area_trunc":
                (("n", "replicate", "size_dist_area_bin"), boot_at),
            "nonboot_size_dist_area_good":
                (("n", "size_dist_area_bin"), nb_ag),
            "nonboot_size_dist_area_trunc":
                (("n", "size_dist_area_bin"), nb_at),
            "boot_haar":
                (("n", "replicate", "haar_bin"), boot_h),
            "nonboot_haar":
                (("n", "haar_bin"), nb_h),
            "boot_sandbox_renyi_q2":
                (("n", "replicate", "sandbox_renyi_bin"), boot_r),
            "nonboot_sandbox_renyi_q2":
                (("n", "sandbox_renyi_bin"), nb_r),
            "size_dist_area_x":
                ("size_dist_area_bin", area_x_log10),
            "haar_x":
                ("haar_bin", haar_lags),
            "sandbox_renyi_x":
                ("sandbox_renyi_bin", renyi_r),
        },
        coords={
            "n": N_VALUES,
            "replicate": np.arange(N_REPLICATES),
        },
        attrs=attrs,
    )
    ds.to_netcdf(out_path)
    print(f"[{case}] wrote {out_path}", flush=True)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", default="output")
    parser.add_argument("--results-dir", default="analysis-results")
    parser.add_argument(
        "--bootstrap-dir", default="analysis-results/bootstrapping",
    )
    parser.add_argument(
        "--cases", nargs="*", default=None,
        help=f"Subset of {CASES_1024}. Default: all three.",
    )
    parser.add_argument("--seed", type=int, default=42)
    parser.add_argument("--device", default="cuda", choices=["cuda", "cpu"])
    args = parser.parse_args()

    scaleinvariance.set_device(args.device)

    cases = args.cases if args.cases else CASES_1024
    for case_idx, case in enumerate(CASES_1024):
        if case not in cases:
            continue
        process_case(
            case, args.output_dir, args.results_dir, args.bootstrap_dir,
            args.seed, case_idx,
        )

    print("\nDone.")


if __name__ == "__main__":
    main()
