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
scaleinvariance.set_device('cuda')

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
        binary_fields, method=method, bins=100, min_length_scale=1,
        return_values=True,
    )
    return {
        f"{prefix}_x": xr.Variable(dim_name, log_x),
        f"{prefix}_y": xr.Variable(dim_name, log_p),
    }


def compute_sandbox_renyi(binary_fields, N):
    """Ensemble sandbox Rényi dimensions for q=[0,1,2,3,4,5]."""
    q_values = np.array([0, 1, 2, 3, 4, 5], dtype=float)
    _, _, bins, Z = objscale.ensemble_sandbox_renyi_dimension(
        binary_fields,
        q=q_values,
        minlength=2,
        interior_circles_only=True,
        return_values=True,
        nbins=25,
        point_reduction_factor=1000,
    )
    result = {}
    result["sandbox_renyi_x"] = xr.Variable("sandbox_renyi_bin", bins)
    for i, q in enumerate(q_values):
        qi = int(q)
        result[f"sandbox_renyi_q{qi}_y"] = xr.Variable("sandbox_renyi_bin", Z[i])
    return result


def compute_box_renyi(binary_fields, N):
    """Ensemble box Rényi dimensions for q=[0,1,2,3,4,5]."""
    q_values = np.array([0, 1, 2, 3, 4, 5], dtype=float)
    _, _, box_sizes, partition = objscale.ensemble_box_renyi_dimension(
        binary_fields,
        q=q_values,
        min_box_size=1,
        return_values=True,
    )
    result = {}
    result["box_renyi_x"] = xr.Variable("box_renyi_bin", box_sizes)
    for i, q in enumerate(q_values):
        qi = int(q)
        result[f"box_renyi_q{qi}_y"] = xr.Variable("box_renyi_bin", partition[i])
    return result


def compute_ind_corr_dim_largest(binary_fields, N):
    """Individual correlation dimension of the largest cloud, averaged."""
    dim_name = "ind_corr_dim_bin"
    all_C_l = []
    ref_radii = None
    ref_len = None
    for i, field in enumerate(binary_fields):
        try:
            _, _, radii, C_l = objscale.individual_correlation_dimension(
                field, n=1, minlength=2, maxlength=N // 2,
                return_C_l=True, nbins=100, point_reduction_factor=10,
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
        "ind_corr_dim_x": xr.Variable(dim_name, ref_radii),
        "ind_corr_dim_y": xr.Variable(dim_name, mean_C_l),
    }


def compute_size_dist(binary_fields, variable, prefix):
    """Finite-array size distribution for a given variable."""
    dim_name = f"{prefix}_bin"
    bins_mid, good, trunc, _ = objscale.finite_array_size_distribution(
        binary_fields, variable, bins=100, min_threshold=1,
    )
    return {
        f"{prefix}_x": xr.Variable(dim_name, bins_mid),
        f"{prefix}_good": xr.Variable(dim_name, good),
        f"{prefix}_trunc": xr.Variable(dim_name, trunc),
    }


def compute_spectrum(files, N):
    """1D power spectrum along axis=0, averaged over realizations."""
    dim_name = "spectrum_bin"
    all_psd = []
    ref_freq = None
    for f in files:
        field = np.load(f)
        freq, psd = scaleinvariance.spectral_analysis(
            field, axis=0, nbins=100, min_wavelength=2, max_wavelength=N,
        )
        if ref_freq is None:
            ref_freq = freq
        all_psd.append(psd)
        del field
    mean_psd = np.mean(all_psd, axis=0)
    return {
        "spectrum_x": xr.Variable(dim_name, ref_freq),
        "spectrum_y": xr.Variable(dim_name, mean_psd),
    }


BATCH_SIZE = 8


def _load_batch(file_list):
    """Load a list of files and stack into a 3D array."""
    arrays = [np.load(f) for f in file_list]
    return np.stack(arrays, axis=0)


def compute_structure_func(files, N):
    """First-order structure function along axis=0, averaged in batches of BATCH_SIZE."""
    dim_name = "structure_func_bin"
    lags = np.unique(np.geomspace(2, N // 2, 100).astype(int))
    batch_results = []
    ref_lags = None
    n_batches = (len(files) + BATCH_SIZE - 1) // BATCH_SIZE
    t0 = time.time()
    for bi, i in enumerate(range(0, len(files), BATCH_SIZE)):
        batch = _load_batch(files[i:i + BATCH_SIZE])
        lag_vals, sf = scaleinvariance.structure_function_analysis(
            batch, order=1, axis=1, max_sep=N // 2, lags=lags,
        )
        if ref_lags is None:
            ref_lags = lag_vals
        batch_results.append(sf)
        del batch
        elapsed = time.time() - t0
        eta = elapsed / (bi + 1) * (n_batches - bi - 1)
        print(f"           batch {bi+1}/{n_batches} ({elapsed:.0f}s elapsed, ~{eta:.0f}s remaining)", flush=True)
    mean_sf = np.mean(batch_results, axis=0)
    return {
        "structure_func_x": xr.Variable(dim_name, ref_lags),
        "structure_func_y": xr.Variable(dim_name, mean_sf),
    }


def compute_haar(files, N):
    """First-order Haar fluctuation along axis=0, averaged in batches of BATCH_SIZE."""
    dim_name = "haar_bin"
    lags = np.unique(np.geomspace(2, N // 2, 100).astype(int))
    batch_results = []
    ref_lags = None
    n_batches = (len(files) + BATCH_SIZE - 1) // BATCH_SIZE
    t0 = time.time()
    for bi, i in enumerate(range(0, len(files), BATCH_SIZE)):
        batch = _load_batch(files[i:i + BATCH_SIZE])
        lag_vals, haar = scaleinvariance.haar_fluctuation_analysis(
            batch, order=1, axis=1, max_sep=N // 2, lags=lags,
        )
        if ref_lags is None:
            ref_lags = lag_vals
        batch_results.append(haar)
        del batch
        elapsed = time.time() - t0
        eta = elapsed / (bi + 1) * (n_batches - bi - 1)
        print(f"           batch {bi+1}/{n_batches} ({elapsed:.0f}s elapsed, ~{eta:.0f}s remaining)", flush=True)
    mean_haar = np.mean(batch_results, axis=0)
    return {
        "haar_x": xr.Variable(dim_name, ref_lags),
        "haar_y": xr.Variable(dim_name, mean_haar),
    }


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
    ("box_renyi_q0_y",
     lambda fields, N: compute_box_renyi(fields, N),
     "binary"),
    ("ind_corr_dim_y",
     lambda fields, N: compute_ind_corr_dim_largest(fields, N),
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
     lambda files, N: compute_spectrum(files, N),
     "raw"),
    ("structure_func_y",
     lambda files, N: compute_structure_func(files, N),
     "raw"),
    ("haar_y",
     lambda files, N: compute_haar(files, N),
     "raw"),
]


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def process_param_set(key, files, size, results_dir):
    """Process one parameter set: compute missing exponents, save to .nc."""
    files = files[:N_REALIZATIONS]
    H, alpha, C1 = parse_filename(files[0])
    threshold = 0.0 if C1 == 0 else 1.0
    N = size
    path = nc_path(results_dir, size, key)
    done = existing_vars(path)

    # Determine which exponents need computing
    needed_binary = []
    needed_raw = []
    for check_var, compute_fn, needs in EXPONENTS:
        if check_var in done:
            continue
        if needs == "binary":
            needed_binary.append((check_var, compute_fn))
        else:
            needed_raw.append((check_var, compute_fn))

    if not needed_binary and not needed_raw:
        print(f"  [{key}] All exponents already computed, skipping")
        return

    # Global attributes
    attrs = dict(
        H=H, C1=C1, threshold=threshold,
        grid_size=N, n_realizations=len(files),
    )
    if alpha is not None:
        attrs["alpha"] = alpha

    all_needed = [(cv, fn, n) for cv, fn, n in
                   [(cv, fn, "binary") for cv, fn in needed_binary] +
                   [(cv, fn, "raw") for cv, fn in needed_raw]]
    total = len(all_needed)
    t_set_start = time.time()

    # Load and compute binary exponents
    if needed_binary:
        print(f"  [{key}] Loading {len(files)} fields for thresholding...",
              flush=True)
        binary_fields = []
        for f in files:
            field = np.load(f)
            binary_fields.append((field > threshold).astype(np.float32))
            del field

        for check_var, compute_fn in needed_binary:
            label = check_var.rsplit("_", 1)[0]
            print(f"  [{key}] Computing {label}...", flush=True)
            t0 = time.time()
            new_vars = compute_fn(binary_fields, N)
            if new_vars:
                save_to_nc(path, new_vars, attrs)
                done_count = len([1 for cv, _, _ in all_needed[:total]
                                  if cv in existing_vars(path)])
                elapsed = time.time() - t_set_start
                eta = elapsed / done_count * (total - done_count) if done_count else 0
                print(f"           done ({time.time() - t0:.1f}s) "
                      f"[{done_count}/{total}, ~{eta:.0f}s remaining]", flush=True)
            else:
                print(f"           no data (skipped)", flush=True)
        del binary_fields

    # Compute raw/continuous exponents
    if needed_raw:
        for check_var, compute_fn in needed_raw:
            label = check_var.rsplit("_", 1)[0]
            print(f"  [{key}] Computing {label} ({len(files)} fields)...",
                  flush=True)
            t0 = time.time()
            new_vars = compute_fn(files, N)
            if new_vars:
                save_to_nc(path, new_vars, attrs)
                done_count = len([1 for cv, _, _ in all_needed[:total]
                                  if cv in existing_vars(path)])
                elapsed = time.time() - t_set_start
                eta = elapsed / done_count * (total - done_count) if done_count else 0
                print(f"           done ({time.time() - t0:.1f}s) "
                      f"[{done_count}/{total}, ~{eta:.0f}s remaining]", flush=True)
            else:
                print(f"           no data (skipped)", flush=True)

    print(f"  [{key}] Saved to {path}")


N_REALIZATIONS = 128  # max number of fields to load per parameter set


def main():
    parser = argparse.ArgumentParser(description="Compute scaling exponents")
    parser.add_argument("--size", type=int, nargs="*", default=None,
                        help="Grid sizes to process (default: all found)")
    parser.add_argument("--params", type=str, nargs="*", default=None,
                        help="Specific parameter sets to process (e.g. H0.3_C10)")
    parser.add_argument("--output-dir", default="output",
                        help="Input data directory (default: output)")
    parser.add_argument("--results-dir", default="analysis-results",
                        help="Results output directory (default: analysis-results)")
    args = parser.parse_args()

    # Discover available sizes
    if args.size:
        sizes = args.size
    else:
        sizes = sorted(
            int(d) for d in os.listdir(args.output_dir)
            if os.path.isdir(os.path.join(args.output_dir, d)) and d.isdigit()
        )

    for size in sizes:
        print(f"\n=== Grid size: {size} ===")
        param_sets = discover_param_sets(args.output_dir, size)
        if not param_sets:
            continue

        # Filter to requested params if specified
        if args.params:
            param_sets = {k: v for k, v in param_sets.items() if k in args.params}

        for key in sorted(param_sets):
            process_param_set(key, param_sets[key], size, args.results_dir)

    print("\nDone.")


if __name__ == "__main__":
    main()
