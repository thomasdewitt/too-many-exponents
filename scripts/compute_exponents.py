"""Compute all scaling exponents for each parameter set and save as NetCDF."""

import argparse
import glob
import os
import re
import time
from collections import defaultdict

import numpy as np
import objscale
import scaleinvariance
import xarray as xr

scaleinvariance.set_numerical_precision('float32')

# Per-size configuration: number of realizations to load and backend device.
SIZE_CONFIG = {
    4096: {"n_realizations": 128, "device": "cuda"},
    8192: {"n_realizations": 32, "device": "cuda"},
}

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def parse_filename(fname):
    """Extract (H, alpha, C1) from a filename like fif_H0.3_alpha2_C10.1_003.npy."""
    base = os.path.basename(fname)
    H = float(re.search(r"H([\d.]+)", base).group(1))
    C1 = float(re.search(r"C1([\d.]+)", base).group(1))
    m_alpha = re.search(r"alpha([\d.]+)", base)
    alpha = float(m_alpha.group(1)) if m_alpha else None
    return H, alpha, C1


def _fmt(x):
    """Format a number: drop trailing .0 for integer-valued floats."""
    if x is None:
        return None
    return str(int(x)) if x == int(x) else str(x)


def param_set_key(H, alpha, C1):
    """Build a string key for a parameter set."""
    if C1 == 0:
        return f"H{_fmt(H)}_C10"
    return f"H{_fmt(H)}_alpha{_fmt(alpha)}_C1{C1}"


def nc_path(results_dir, size, key):
    """Path to the .nc file for a given parameter set."""
    d = os.path.join(results_dir, str(size))
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, f"{key}.nc")


def discover_param_sets(output_dir, size):
    """Discover all parameter sets and their files in output/SIZE/."""
    pattern = os.path.join(output_dir, str(size), "fif_*.npy")
    files = sorted(glob.glob(pattern))
    if not files:
        print(f"  No files in {os.path.join(output_dir, str(size))}")
        return {}

    groups = defaultdict(list)
    for f in files:
        H, alpha, C1 = parse_filename(f)
        key = param_set_key(H, alpha, C1)
        groups[key] = groups.get(key, [])
        groups[key].append(f)
    # Sort file lists
    for key in groups:
        groups[key] = sorted(groups[key])
    return dict(groups)


def existing_vars(path):
    """Return set of variable names already in a .nc file, or empty set."""
    if not os.path.exists(path):
        return set()
    with xr.open_dataset(path) as ds:
        return set(ds.data_vars)


def save_to_nc(path, new_vars, attrs):
    """Merge new variables into an existing (or new) .nc file."""
    ds_new = xr.Dataset(new_vars, attrs=attrs)
    if os.path.exists(path):
        with xr.open_dataset(path) as ds_old:
            ds_merged = ds_old.load()
        ds_merged.update(ds_new)
        ds_merged.attrs.update(attrs)
        ds_merged.to_netcdf(path)
    else:
        ds_new.to_netcdf(path)


# ---------------------------------------------------------------------------
# Exponent computation functions
# ---------------------------------------------------------------------------

def compute_ind_fractal_dim(binary_fields, method, prefix):
    """Individual fractal dimension for a given method string."""
    dim_name = f"{prefix}_bin"
    _, _, log_x, log_p = objscale.individual_fractal_dimension(
        binary_fields, method=method, bins=50, min_length_scale=1,
        return_values=True,
    )
    return {
        f"{prefix}_x": xr.Variable(dim_name, log_x),
        f"{prefix}_y": xr.Variable(dim_name, log_p),
    }


RENYI_Q = np.arange(0, 5.25, 0.25)


def _q_label(q):
    """Format q value for variable names: 0.0 -> 'q0', 1.25 -> 'q1.25'."""
    return f"q{q:g}"


def compute_sandbox_renyi(binary_fields, N):
    """Ensemble sandbox Rényi dimensions for q=0 to 5 in steps of 0.25."""
    _, _, bins, Z = objscale.ensemble_sandbox_renyi_dimension(
        binary_fields,
        q=RENYI_Q,
        minlength=2,
        interior_circles_only=True,
        return_values=True,
        nbins=50,
        point_reduction_factor=100,
    )
    result = {}
    result["sandbox_renyi_x"] = xr.Variable("sandbox_renyi_bin", bins)
    for i, q in enumerate(RENYI_Q):
        result[f"sandbox_renyi_{_q_label(q)}_y"] = xr.Variable("sandbox_renyi_bin", Z[i])
    return result


def compute_sandbox_renyi_open(binary_fields, N):
    """Sandbox Rényi family with interior_circles_only=False (boundary-truncated).

    Companion to :func:`compute_sandbox_renyi`. All centers admissible,
    so circles near the domain edge get truncated — used to demonstrate
    the finite-domain boundary-bias artifact.
    """
    _, _, bins, Z = objscale.ensemble_sandbox_renyi_dimension(
        binary_fields,
        q=RENYI_Q,
        minlength=2,
        interior_circles_only=False,
        return_values=True,
        nbins=50,
        point_reduction_factor=100,
    )
    result = {}
    result["sandbox_renyi_open_x"] = xr.Variable("sandbox_renyi_open_bin", bins)
    for i, q in enumerate(RENYI_Q):
        result[f"sandbox_renyi_open_{_q_label(q)}_y"] = xr.Variable(
            "sandbox_renyi_open_bin", Z[i]
        )
    return result


def compute_box_renyi(binary_fields, N):
    """Ensemble box Rényi dimensions for q=0 to 5 in steps of 0.25."""
    _, _, box_sizes, partition = objscale.ensemble_box_renyi_dimension(
        binary_fields,
        q=RENYI_Q,
        min_box_size=1,
        return_values=True,
    )
    result = {}
    result["box_renyi_x"] = xr.Variable("box_renyi_bin", box_sizes)
    for i, q in enumerate(RENYI_Q):
        result[f"box_renyi_{_q_label(q)}_y"] = xr.Variable("box_renyi_bin", partition[i])
    return result


def compute_sandbox_renyi_excd(binary_fields, N):
    """Sandbox Rényi family on the exceedance set (set='ones')."""
    _, _, bins, Z = objscale.ensemble_sandbox_renyi_dimension(
        binary_fields,
        q=RENYI_Q,
        set='ones',
        minlength=2,
        interior_circles_only=True,
        return_values=True,
        nbins=50,
        point_reduction_factor=10000,
    )
    result = {}
    result["sandbox_renyi_excd_x"] = xr.Variable("sandbox_renyi_excd_bin", bins)
    for i, q in enumerate(RENYI_Q):
        result[f"sandbox_renyi_excd_{_q_label(q)}_y"] = xr.Variable(
            "sandbox_renyi_excd_bin", Z[i]
        )
    return result


def compute_sandbox_renyi_open_excd(binary_fields, N):
    """Sandbox Rényi family on the exceedance set, boundary-truncated centers."""
    _, _, bins, Z = objscale.ensemble_sandbox_renyi_dimension(
        binary_fields,
        q=RENYI_Q,
        set='ones',
        minlength=2,
        interior_circles_only=False,
        return_values=True,
        nbins=50,
        point_reduction_factor=10000,
    )
    result = {}
    result["sandbox_renyi_open_excd_x"] = xr.Variable("sandbox_renyi_open_excd_bin", bins)
    for i, q in enumerate(RENYI_Q):
        result[f"sandbox_renyi_open_excd_{_q_label(q)}_y"] = xr.Variable(
            "sandbox_renyi_open_excd_bin", Z[i]
        )
    return result


def compute_box_renyi_excd(binary_fields, N):
    """Box Rényi family on the exceedance set (set='ones')."""
    _, _, box_sizes, partition = objscale.ensemble_box_renyi_dimension(
        binary_fields,
        q=RENYI_Q,
        set='ones',
        min_box_size=1,
        return_values=True,
    )
    result = {}
    result["box_renyi_excd_x"] = xr.Variable("box_renyi_excd_bin", box_sizes)
    for i, q in enumerate(RENYI_Q):
        result[f"box_renyi_excd_{_q_label(q)}_y"] = xr.Variable(
            "box_renyi_excd_bin", partition[i]
        )
    return result


def compute_ind_corr_dim_largest(binary_fields, N, filled=True, prefix="ind_corr_dim"):
    """Individual correlation dimension of the largest cloud, averaged."""
    dim_name = f"{prefix}_bin"
    all_C_l = []
    ref_radii = None
    ref_len = None
    for i, field in enumerate(binary_fields):
        try:
            _, _, radii, C_l = objscale.individual_correlation_dimension(
                field, n=1, minlength=2, maxlength=N // 2,
                return_C_l=True, nbins=50, point_reduction_factor=10,
                filled=filled,
            )
            if ref_radii is None:
                ref_radii = radii
                ref_len = len(radii)
            if len(C_l) == ref_len:
                all_C_l.append(C_l)
        except Exception:
            continue
    if not all_C_l:
        return {}
    mean_C_l = np.mean(all_C_l, axis=0)
    return {
        f"{prefix}_x": xr.Variable(dim_name, ref_radii),
        f"{prefix}_y": xr.Variable(dim_name, mean_C_l),
    }


def compute_size_dist(binary_fields, variable, prefix):
    """Finite-array size distribution for a given variable."""
    dim_name = f"{prefix}_bin"
    bins_mid, good, trunc, _ = objscale.finite_array_size_distribution(
        binary_fields, variable, bins=50, min_threshold=1,
    )
    return {
        f"{prefix}_x": xr.Variable(dim_name, bins_mid),
        f"{prefix}_good": xr.Variable(dim_name, good),
        f"{prefix}_trunc": xr.Variable(dim_name, trunc),
    }


def compute_spectrum(raw_fields, N):
    """1D power spectrum along axis=0, averaged over realizations."""
    dim_name = "spectrum_bin"
    all_psd = []
    ref_freq = None
    for field in raw_fields:
        freq, psd = scaleinvariance.power_spectrum_binned(
            field, axis=0, nbins=50, min_wavelength=2, max_wavelength=N,
        )
        if ref_freq is None:
            ref_freq = freq
        all_psd.append(psd)
    mean_psd = np.mean(all_psd, axis=0)
    return {
        "spectrum_x": xr.Variable(dim_name, ref_freq),
        "spectrum_y": xr.Variable(dim_name, mean_psd),
    }


# --- Lag-list helpers ------------------------------------------------------
# Extracted so ad-hoc analysis scripts (e.g.
# scripts/hurst_structure_vs_haar_fbm_subsampled.py) can use the same recipe.

def _sf_lags(N):
    """Lag list for structure functions: ~47 unique integers from a
    50-point geomspace truncated to int, plus lag=1 prepended so the
    smallest-scale SF point (consecutive-pixel difference) is available
    for the SF-vs-Haar comparison figure. Without this point, the SF
    curve starts at r=2 and visually misses where SF(1) ↔ Haar(2)."""
    return np.unique(np.concatenate([[1], np.geomspace(2, N // 2, 50).astype(int)]))


def _haar_lags(N):
    """Lag list for Haar fluctuations — round-to-nearest-even.
    scaleinvariance.haar_fluctuation silently returns NaN for odd lags
    (the wavelet's two halves can't be equal-sized), so snap the
    50-point geomspace onto the nearest even integer before passing in.
    Yields ~30 unique even lags from 2 to N/2."""
    raw = np.geomspace(2, N // 2, 50)
    return np.unique((2 * np.round(raw / 2)).astype(int))


def _q_prefix(family: str, q: float) -> str:
    """Variable prefix for one (family, q) pair: 'haar'/'structure_func' for
    q=1 (the canonical curve, suffix-less), otherwise
    'haar_order_q{q:g}'/'structure_func_order_q{q:g}'."""
    return family if q == 1.0 else f"{family}_order_q{q:g}"


def compute_structure_func(raw_fields, N):
    """Structure function at all canonical orders, averaged over realizations.

    Vectorized across orders: scaleinvariance.structure_function with an
    array `order` arg computes |delta| once per lag and reuses it across
    orders, so this is roughly n_orders× faster than looping in Python.
    Emits both the canonical (suffix-less) variables and each
    `_order_q{q:g}` variant in one call.
    """
    lags = _sf_lags(N)
    orders = np.asarray([1.0] + SF_HAAR_ORDERS_NEW)
    accum = None
    ref_lags = None
    for field in raw_fields:
        lag_vals, sf = scaleinvariance.structure_function(
            field, order=orders, axis=0, max_sep=N // 2, lags=lags,
        )
        # sf shape: (n_orders, n_lags)
        if accum is None:
            accum = np.zeros_like(sf, dtype=np.float64)
            ref_lags = lag_vals
        accum += sf
    mean_sf = accum / len(raw_fields)

    result = {}
    for i, q in enumerate(orders):
        prefix = _q_prefix("structure_func", float(q))
        dim_name = f"{prefix}_bin"
        result[f"{prefix}_x"] = xr.Variable(dim_name, ref_lags)
        result[f"{prefix}_y"] = xr.Variable(dim_name, mean_sf[i])
    return result


def _wsa_bin_edges(N, n_bins=30, min_area=10):
    """Fixed log-spaced width bin edges for the sqrt-area-vs-width scaling.

    Edges run from sqrt(min_area) (the smallest width compatible with the
    area floor) up to N (largest possible bounding-box width on an NxN
    grid). Using fixed edges — rather than data-driven `logw.min/max` —
    keeps bins comparable across realizations, parameter sets, and
    grid sizes.
    """
    w_min = float(np.sqrt(min_area))
    return np.geomspace(w_min, float(N), n_bins + 1)


def _wsa_bin(widths, areas, edges, min_area=10, min_count=5):
    """Log-bin widths by `edges`; return (bin_mid_linear, mean_sqrt_a, counts).

    Standardized port of the original per-field `bin_w_vs_sqrta` routine
    (formerly scripts/empirical_w_vs_sqrta.py, now removed). Differences:
    - Bin edges are passed in (typically fixed log-spaced) rather than
      derived from data min/max.
    - Returns LINEAR bin midpoints (geometric mid of each log-bin) and
      LINEAR mean(sqrt(area)) — log only at plot time.

    Bins with fewer than `min_count` clouds emit NaN for the mean, to
    keep the curve from chasing single-cloud outliers.
    """
    widths = np.asarray(widths, dtype=np.float64)
    areas = np.asarray(areas, dtype=np.float64)
    mask = (areas >= min_area) & (widths > 0) & np.isfinite(widths)
    widths, areas = widths[mask], areas[mask]
    n_bins = edges.size - 1
    bin_mid = np.sqrt(edges[:-1] * edges[1:])  # geometric mid of log-bin
    if widths.size == 0:
        return bin_mid, np.full(n_bins, np.nan), np.zeros(n_bins, dtype=np.int64)

    sqrt_a = np.sqrt(areas)
    bin_idx = np.clip(np.digitize(widths, edges) - 1, 0, n_bins - 1)
    counts = np.bincount(bin_idx, minlength=n_bins).astype(np.int64)
    sums = np.bincount(bin_idx, weights=sqrt_a, minlength=n_bins)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_sqrt_a = np.where(counts > 0, sums / np.maximum(counts, 1), np.nan)
        mean_sqrt_a[counts < min_count] = np.nan
    return bin_mid, mean_sqrt_a, counts


def compute_width_sqrt_area(binary_fields, N):
    """Binned <sqrt(area)> vs bounding-box width for filled & unfilled clouds.

    Per realization, label connected components (raw = "unfilled") and
    label-after-hole-fill ("filled"), extracting bounding-box width and
    pixel area for each cloud. Concatenate across realizations, then
    log-bin by width on the fixed grid `_wsa_bin_edges(N)` and store
    mean(sqrt(area)) per bin for both populations.

    This is the standardized version of the original per-field routine
    (formerly scripts/empirical_w_vs_sqrta.py), which directly verifies
    the `w ∝ sqrt(a_f)` bridge claim for filled clouds and contrasts
    against the shallower unfilled curve (slope D_excd/2).
    """
    edges = _wsa_bin_edges(N)
    w_uf_all, a_uf_all, w_f_all, a_f_all = [], [], [], []
    for field in binary_fields:
        arr = np.asarray(field, dtype=np.float32)
        # Match the object population used by objscale.individual_fractal_dimension,
        # which removes border-touching clouds before measuring. Without this the
        # w-vs-sqrt(a) bridge aggregates truncated edge clouds that the individual-
        # dimension estimates exclude, biasing the comparison at exactly the scale
        # of the (small) filled/unfilled difference. Border removal first, then
        # hole-fill for the filled population, mirroring objscale's internal order.
        arr = objscale.remove_structures_touching_border_nan(arr).astype(np.float32)
        x_sizes = np.ones_like(arr, dtype=np.float32)
        y_sizes = np.ones_like(arr, dtype=np.float32)
        _, area_uf, _, width_uf = objscale.get_structure_props(
            arr, x_sizes, y_sizes,
        )
        arr_filled = objscale.remove_structure_holes(arr).astype(np.float32)
        _, area_f, _, width_f = objscale.get_structure_props(
            arr_filled, x_sizes, y_sizes,
        )
        w_uf_all.append(width_uf)
        a_uf_all.append(area_uf)
        w_f_all.append(width_f)
        a_f_all.append(area_f)

    def _cat(parts):
        return np.concatenate(parts) if parts else np.array([], dtype=np.float64)

    w_uf, a_uf = _cat(w_uf_all), _cat(a_uf_all)
    w_f, a_f = _cat(w_f_all), _cat(a_f_all)

    mid_f, y_f, n_f = _wsa_bin(w_f, a_f, edges)
    mid_uf, y_uf, n_uf = _wsa_bin(w_uf, a_uf, edges)

    return {
        "width_sqrt_area_filled_x":
            xr.Variable("width_sqrt_area_filled_bin", mid_f),
        "width_sqrt_area_filled_y":
            xr.Variable("width_sqrt_area_filled_bin", y_f),
        "width_sqrt_area_filled_n":
            xr.Variable("width_sqrt_area_filled_bin", n_f),
        "width_sqrt_area_unfilled_x":
            xr.Variable("width_sqrt_area_unfilled_bin", mid_uf),
        "width_sqrt_area_unfilled_y":
            xr.Variable("width_sqrt_area_unfilled_bin", y_uf),
        "width_sqrt_area_unfilled_n":
            xr.Variable("width_sqrt_area_unfilled_bin", n_uf),
    }


def compute_haar(raw_fields, N):
    """Haar fluctuation at all canonical orders, averaged over realizations.

    Same vectorization story as compute_structure_func — Haar convolution
    is computed once per lag and reused across orders. Lag list is
    round-to-nearest-even (see _haar_lags) so we don't get NaN at odd
    lags.
    """
    lags = _haar_lags(N)
    orders = np.asarray([1.0] + SF_HAAR_ORDERS_NEW)
    accum = None
    ref_lags = None
    for field in raw_fields:
        lag_vals, haar = scaleinvariance.haar_fluctuation(
            field, order=orders, axis=0, max_sep=N // 2, lags=lags,
        )
        if accum is None:
            accum = np.zeros_like(haar, dtype=np.float64)
            ref_lags = lag_vals
        accum += haar
    mean_haar = accum / len(raw_fields)

    result = {}
    for i, q in enumerate(orders):
        prefix = _q_prefix("haar", float(q))
        dim_name = f"{prefix}_bin"
        result[f"{prefix}_x"] = xr.Variable(dim_name, ref_lags)
        result[f"{prefix}_y"] = xr.Variable(dim_name, mean_haar[i])
    return result


# ---------------------------------------------------------------------------
# Multi-threshold / multi-order configuration
# ---------------------------------------------------------------------------

# Extra SF/Haar orders to compute alongside canonical order=1.
SF_HAAR_ORDERS_NEW = [0.5, 1.5, 2.0, 2.5, 3.0]

# FIF thresholds: ensemble percentiles. Mean (= canonical, p≈50 for symmetric
# distributions but p≠50 for FIF) lives in the canonical file, so the
# non-canonical set is [5, 20, 50, 80, 95]. The 5/95 tails are where
# multifractal scaling differences should be most pronounced.
FIF_PERCENTILES = [5, 20, 50, 80, 95]

# fBm thresholds: ensemble percentiles. fBm is symmetric so the median
# (p=50) coincides with the canonical threshold (= 0 = mean); skip it
# to avoid a redundant variant file. The 5/95 tails are added for
# parity with FIF.
FBM_PERCENTILES = [5, 20, 80, 95]


def ensemble_percentiles(raw_fields, percentiles):
    """Ensemble percentiles computed on all samples concatenated.

    Used for both fBm and FIF non-canonical thresholds. Float32 input is
    preserved (percentile is a sorted-order operation, so dtype doesn't
    affect accuracy and float64 promotion would double the memory).
    """
    all_samples = np.concatenate([f.ravel() for f in raw_fields])
    result = np.percentile(all_samples, percentiles)
    del all_samples
    return [float(v) for v in np.atleast_1d(result)]


# ---------------------------------------------------------------------------
# Registry of all exponents
# ---------------------------------------------------------------------------

# Each entry: (check_var, compute_fn, needs)
#   check_var: a variable name to look for in existing .nc
#   compute_fn: callable(binary_fields_or_stacked, N) -> dict of xr.Variables
#   needs: "binary" or "raw"

EXPONENTS = [
    ("ind_frac_filled_pa_y",
     lambda fields, N: compute_ind_fractal_dim(fields, "filled perimeter vs filled area", "ind_frac_filled_pa"),
     "binary"),
    ("ind_frac_unfilled_pa_y",
     lambda fields, N: compute_ind_fractal_dim(fields, "summed perimeter vs unfilled area", "ind_frac_unfilled_pa"),
     "binary"),
    ("ind_frac_filled_pw_y",
     lambda fields, N: compute_ind_fractal_dim(fields, "filled perimeter vs width", "ind_frac_filled_pw"),
     "binary"),
    ("ind_frac_filled_ph_y",
     lambda fields, N: compute_ind_fractal_dim(fields, "filled perimeter vs height", "ind_frac_filled_ph"),
     "binary"),
    ("ind_frac_unfilled_pw_y",
     lambda fields, N: compute_ind_fractal_dim(fields, "summed perimeter vs width", "ind_frac_unfilled_pw"),
     "binary"),
    ("ind_frac_unfilled_ph_y",
     lambda fields, N: compute_ind_fractal_dim(fields, "summed perimeter vs height", "ind_frac_unfilled_ph"),
     "binary"),
    ("sandbox_renyi_q0_y",
     lambda fields, N: compute_sandbox_renyi(fields, N),
     "binary"),
    ("sandbox_renyi_open_q0_y",
     lambda fields, N: compute_sandbox_renyi_open(fields, N),
     "binary"),
    ("box_renyi_q0_y",
     lambda fields, N: compute_box_renyi(fields, N),
     "binary"),
    ("sandbox_renyi_excd_q0_y",
     lambda fields, N: compute_sandbox_renyi_excd(fields, N),
     "binary"),
    ("sandbox_renyi_open_excd_q0_y",
     lambda fields, N: compute_sandbox_renyi_open_excd(fields, N),
     "binary"),
    ("box_renyi_excd_q0_y",
     lambda fields, N: compute_box_renyi_excd(fields, N),
     "binary"),

    # Binned <sqrt(area)> vs bounding-box width, for filled and unfilled
    # clouds. Standardized version of the original per-field routine:
    # the filled curve sits on slope 1 (the w ∝ sqrt(a_f) bridge) and
    # the unfilled curve on D_excd/2. One registry entry emits all six
    # variables (x/y/n × filled/unfilled) in one call.
    ("width_sqrt_area_filled_y", compute_width_sqrt_area, "binary"),

    ("ind_corr_dim_y",
     lambda fields, N: compute_ind_corr_dim_largest(fields, N, filled=True, prefix="ind_corr_dim"),
     "binary"),
    ("ind_corr_dim_unfilled_y",
     lambda fields, N: compute_ind_corr_dim_largest(fields, N, filled=False, prefix="ind_corr_dim_unfilled"),
     "binary"),
    ("size_dist_area_good",
     lambda fields, N: compute_size_dist(fields, "area", "size_dist_area"),
     "binary"),
    ("size_dist_perim_good",
     lambda fields, N: compute_size_dist(fields, "summed perimeter", "size_dist_perim"),
     "binary"),
    ("size_dist_width_good",
     lambda fields, N: compute_size_dist(fields, "width", "size_dist_width"),
     "binary"),
    ("size_dist_nested_perim_good",
     lambda fields, N: compute_size_dist(fields, "nested perimeter", "size_dist_nested_perim"),
     "binary"),
    ("spectrum_y",
     lambda fields, N: compute_spectrum(fields, N),
     "raw"),
    # SF and Haar each emit all orders (canonical + every q in
    # SF_HAAR_ORDERS_NEW) from a single vectorized call. The check_var is
    # the canonical (suffix-less) `_y` for each family — so the family
    # re-runs as a unit whenever the canonical variable is missing. (If
    # you want to add a new q later without recomputing the rest, you'd
    # need to split the registry per-order again.)
    ("structure_func_y", compute_structure_func, "raw"),
    ("haar_y", compute_haar, "raw"),
]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def _run_steps(needed, fields, N, path, attrs, label_tag, step_state, total):
    """Compute each (check_var, compute_fn) entry, save, and print progress."""
    for check_var, compute_fn in needed:
        step_state[0] += 1
        label = check_var.rsplit("_", 1)[0]
        print(f"  [{label_tag}] {step_state[0]}/{total} {label}...", end="", flush=True)
        t0 = time.time()
        new_vars = compute_fn(fields, N)
        if new_vars:
            save_to_nc(path, new_vars, attrs)
            print(f" {time.time() - t0:.1f}s", flush=True)
        else:
            print(f" skipped", flush=True)


def _split_needed(done):
    """Split EXPONENTS into (binary, raw) entries not yet present in `done`."""
    needed_binary = []
    needed_raw = []
    for check_var, compute_fn, needs in EXPONENTS:
        if check_var in done:
            continue
        (needed_binary if needs == "binary" else needed_raw).append((check_var, compute_fn))
    return needed_binary, needed_raw


def process_param_set(key, files, size, results_dir, n_realizations):
    """Process one parameter set: canonical .nc plus per-threshold _mt_* files."""
    files = files[:n_realizations]
    H, alpha, C1 = parse_filename(files[0])
    is_fif = (C1 != 0)
    canonical_threshold = 1.0 if is_fif else 0.0
    N = size

    # Canonical work
    canonical_path = nc_path(results_dir, size, key)
    canon_binary, canon_raw = _split_needed(existing_vars(canonical_path))

    # Threshold variants. Both fBm and FIF use ensemble percentiles for
    # the non-canonical thresholds. The (previously used) FIF moment
    # thresholds wrote _mt_q{q} files; those files are left in place but
    # the registry will no longer touch them.
    thr_percentiles = FIF_PERCENTILES if is_fif else FBM_PERCENTILES
    thr_specs = [(f"{key}_mt_p{p}", p, "percentile") for p in thr_percentiles]

    thr_work = []  # list of (thr_key, path, param, kind, needed_binary)
    for thr_key, thr_param, kind in thr_specs:
        thr_path = nc_path(results_dir, size, thr_key)
        needed_b, _ = _split_needed(existing_vars(thr_path))
        if needed_b:
            thr_work.append((thr_key, thr_path, thr_param, kind, needed_b))

    if not canon_binary and not canon_raw and not thr_work:
        print(f"  [{key}] All exponents already computed, skipping")
        return

    total = len(canon_binary) + len(canon_raw) + sum(len(w[4]) for w in thr_work)
    step_state = [0]

    # Load raw fields once.
    print(f"  [{key}] loading {len(files)} raw fields...", flush=True)
    t_load = time.time()
    raw_fields = [np.load(f).astype(np.float32, copy=False) for f in files]
    print(f"  [{key}] loaded in {time.time() - t_load:.1f}s", flush=True)

    canon_attrs = dict(
        H=H, C1=C1, threshold=canonical_threshold,
        grid_size=N, n_realizations=len(files),
    )
    if alpha is not None:
        canon_attrs["alpha"] = alpha

    # Canonical binary exponents.
    if canon_binary:
        binary_fields = [(f > canonical_threshold).astype(np.float32) for f in raw_fields]
        _run_steps(canon_binary, binary_fields, N, canonical_path, canon_attrs,
                   key, step_state, total)
        del binary_fields

    # Canonical raw exponents.
    if canon_raw:
        _run_steps(canon_raw, raw_fields, N, canonical_path, canon_attrs,
                   key, step_state, total)

    # Threshold variants.
    if thr_work:
        params_all = [s[1] for s in thr_specs]
        thr_vals_all = ensemble_percentiles(raw_fields, params_all)
        thr_val_map = {p: v for (_, p, _), v in zip(thr_specs, thr_vals_all)}
        print(f"  [{key}] ensemble thresholds: " +
              ", ".join(f"{p}->{thr_val_map[p]:.4g}" for p in params_all), flush=True)

        for thr_key, thr_path, thr_param, kind, needed_b in thr_work:
            threshold = thr_val_map[thr_param]
            attrs = dict(
                H=H, C1=C1, threshold=threshold,
                threshold_kind=kind, threshold_param=thr_param,
                grid_size=N, n_realizations=len(files),
            )
            if alpha is not None:
                attrs["alpha"] = alpha
            binary_fields = [(f > threshold).astype(np.float32) for f in raw_fields]
            _run_steps(needed_b, binary_fields, N, thr_path, attrs,
                       thr_key, step_state, total)
            del binary_fields

    del raw_fields


def main():
    parser = argparse.ArgumentParser(description="Compute scaling exponents")
    parser.add_argument("--size", type=int, required=True, choices=sorted(SIZE_CONFIG),
                        help="Grid size to process (one of: %(choices)s)")
    parser.add_argument("--params", type=str, nargs="*", default=None,
                        help="Specific parameter sets to process (e.g. H0.3_C10)")
    parser.add_argument("--output-dir", default="output",
                        help="Input data directory (default: output)")
    parser.add_argument("--results-dir", default="analysis-results",
                        help="Results output directory (default: analysis-results)")
    args = parser.parse_args()

    size = args.size
    cfg = SIZE_CONFIG[size]
    scaleinvariance.set_device(cfg["device"])
    n_realizations = cfg["n_realizations"]

    print(f"\n=== Grid size: {size} (device={cfg['device']}, n_realizations={n_realizations}) ===")
    param_sets = discover_param_sets(args.output_dir, size)
    if not param_sets:
        print("\nDone.")
        return

    # Filter to requested params if specified
    if args.params:
        param_sets = {k: v for k, v in param_sets.items() if k in args.params}

    keys = sorted(param_sets)
    t_size_start = time.time()
    for ki, key in enumerate(keys):
        process_param_set(key, param_sets[key], size, args.results_dir, n_realizations)
        elapsed = time.time() - t_size_start
        eta = elapsed / (ki + 1) * (len(keys) - ki - 1)
        print(f"  [{key}] Done ({elapsed:.0f}s elapsed, ~{eta:.0f}s remaining for size {size})", flush=True)

    print("\nDone.")


if __name__ == "__main__":
    main()
