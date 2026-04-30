"""Finite-size convergence of three linear scaling functions.

For grid sizes 256..16384 in powers of 2, generate H=0.5 fBm fields.
Design invariant: every chunk contains N_max² = 268M pixels, and every
size has exactly N_CHUNKS = 10 chunks. Total pixels per size is then
10 × N_max² identically, so:

    fpc        = (N_max / N)²
    total_fld  = N_CHUNKS × fpc

    N       fpc   total fields   n_chunks
    256    4096      40960           10
    512    1024      10240           10
    1024    256       2560           10
    2048     64        640           10
    4096     16        160           10
    8192      4         40           10
    16384     1         10           10

For each chunk, generate (or load) the fBm fields, threshold at zero
(the distributional mean for fBm), and compute three scaling functions
over the chunk:

    - area size distribution         (bin counts: linear over fields)
    - order-1 structure function     (per-field, averaged within chunk)
    - q=2 sandbox Rényi Z_2(r)       (partition fn: linear over fields)

All three aggregate exactly across chunks. Per-chunk values are saved
so a downstream plotting script can show the running cumulative.

Backend: torch + CPU + float32.
Fields  → output/finite_size/{N}/fbm_H0.5_{idx:04d}.npy
Results → analysis-results/finite_size/{N}.nc
"""

import argparse
import gc
import os
import time

import numpy as np
import objscale
import scaleinvariance
import xarray as xr

scaleinvariance.set_backend("torch")
scaleinvariance.set_device("cpu")
scaleinvariance.set_numerical_precision("float32")

N_MAX = 16384
SIZES = [256, 512, 1024, 2048, 4096, 8192, N_MAX]

H_VALUE = 0.5
THRESHOLD = 0.0          # distributional mean for fBm
N_CHUNKS = 10            # identical across sizes; each chunk = N_max² pixels
N_AREA_BINS = 50
N_SF_LAGS = 50
N_RENYI_BINS = 50
RENYI_Q = 2.0
RENYI_POINT_REDUCTION = 100


# ---------------------------------------------------------------------------
# Planning
# ---------------------------------------------------------------------------

def fields_per_chunk(N):
    """(N_max/N)² — each chunk contains N_max² pixels."""
    return (N_MAX // N) ** 2


def fields_for_size(N):
    return N_CHUNKS * fields_per_chunk(N)


def chunk_plan(N):
    return N_CHUNKS, fields_per_chunk(N)


# ---------------------------------------------------------------------------
# Bin recipes (match the 4096 canonical analysis)
# ---------------------------------------------------------------------------

def area_log10_edges(N):
    """50 log-spaced area bins from 1 pixel to the full array (N²).

    The 4096 canonical analysis has its 50 bin edges spanning exactly
    [1, N²] in log10 area; we reproduce that recipe at every N.
    """
    return np.linspace(0.0, np.log10(N * N), N_AREA_BINS + 1)


def sf_lags_for(N):
    return np.unique(np.geomspace(2, N // 2, N_SF_LAGS).astype(int))


# ---------------------------------------------------------------------------
# I/O
# ---------------------------------------------------------------------------

def field_path(fields_dir, idx):
    return os.path.join(fields_dir, f"fbm_H{H_VALUE}_{idx:04d}.npy")


def generate_or_load(N, indices, fields_dir):
    out = np.empty((len(indices), N, N), dtype=np.float32)
    for k, idx in enumerate(indices):
        p = field_path(fields_dir, int(idx))
        if os.path.exists(p):
            out[k] = np.load(p)
        else:
            field = scaleinvariance.fBm_ND_circulant(
                (N, N), H=H_VALUE, periodic=False,
            ).astype(np.float32, copy=False)
            np.save(p, field)
            out[k] = field
    return out


# ---------------------------------------------------------------------------
# Per-chunk metrics
# ---------------------------------------------------------------------------

def compute_chunk_metrics(fields, area_edges, lags):
    """Per-chunk: bin counts, mean order-1 SF, Z_2(r), Rényi bin centres."""
    binaries = (fields > THRESHOLD).astype(np.float32)
    n = fields.shape[0]
    N = fields.shape[1]

    _, good, trunc, _ = objscale.finite_array_size_distribution(
        list(binaries), "area", bins=area_edges, min_threshold=1,
    )
    good = np.asarray(good, dtype=np.float64)
    trunc = np.asarray(trunc, dtype=np.float64)

    sf_sum = np.zeros(len(lags), dtype=np.float64)
    for i in range(n):
        _, sf = scaleinvariance.structure_function(
            fields[i], order=1, axis=0, max_sep=N // 2, lags=lags,
        )
        sf_sum += np.asarray(sf, dtype=np.float64)
    sf_mean = sf_sum / n

    _, _, renyi_x, Z = objscale.ensemble_sandbox_renyi_dimension(
        list(binaries), q=RENYI_Q, minlength=2,
        interior_circles_only=False, nbins=N_RENYI_BINS,
        point_reduction_factor=RENYI_POINT_REDUCTION, return_values=True,
    )
    Z = np.asarray(Z, dtype=np.float64).squeeze()
    return good, trunc, sf_mean, Z, np.asarray(renyi_x, dtype=np.float64)


# ---------------------------------------------------------------------------
# Per-size driver
# ---------------------------------------------------------------------------

def process_size(N, fields_dir, results_dir):
    n_chunks, fpc = chunk_plan(N)
    total_fields = n_chunks * fpc
    print(f"\n[{N}] total_fields={total_fields}, fpc={fpc}, n_chunks={n_chunks}",
          flush=True)

    edges = area_log10_edges(N)
    lags = sf_lags_for(N)
    area_x = 0.5 * (edges[:-1] + edges[1:])

    chunk_good = np.zeros((n_chunks, N_AREA_BINS), dtype=np.float64)
    chunk_trunc = np.zeros((n_chunks, N_AREA_BINS), dtype=np.float64)
    chunk_sf = np.zeros((n_chunks, len(lags)), dtype=np.float64)
    chunk_n = np.zeros(n_chunks, dtype=np.int64)
    chunk_Z = np.zeros((n_chunks, N_RENYI_BINS), dtype=np.float64)
    renyi_x_ref = None

    t_size = time.time()
    for c in range(n_chunks):
        idx0 = c * fpc
        idx1 = min(idx0 + fpc, total_fields)
        indices = np.arange(idx0, idx1)
        n = len(indices)

        t0 = time.time()
        fields = generate_or_load(N, indices, fields_dir)
        t_gen = time.time() - t0

        t0 = time.time()
        good, trunc, sfm, Z, rx = compute_chunk_metrics(fields, edges, lags)
        t_comp = time.time() - t0

        if renyi_x_ref is None:
            renyi_x_ref = rx
        elif not np.allclose(rx, renyi_x_ref, rtol=1e-6, atol=0):
            print(f"[{N}]   WARNING: renyi bins differ chunk {c}: "
                  f"max |Δ|={np.max(np.abs(rx - renyi_x_ref)):.3g}",
                  flush=True)

        chunk_good[c] = good
        chunk_trunc[c] = trunc
        chunk_sf[c] = sfm
        chunk_n[c] = n
        chunk_Z[c] = Z

        elapsed = time.time() - t_size
        print(f"[{N}]   chunk {c+1}/{n_chunks}: n={n}, gen={t_gen:.1f}s, "
              f"compute={t_comp:.1f}s, elapsed={elapsed:.0f}s", flush=True)

        del fields
        gc.collect()

    out_path = os.path.join(results_dir, f"{N}.nc")
    ds = xr.Dataset(
        data_vars={
            "size_dist_area_good": (("chunk", "size_dist_area_bin"), chunk_good),
            "size_dist_area_trunc": (("chunk", "size_dist_area_bin"), chunk_trunc),
            "structure_func": (("chunk", "structure_func_bin"), chunk_sf),
            "sandbox_renyi_q2": (("chunk", "sandbox_renyi_bin"), chunk_Z),
            "chunk_n_fields": ("chunk", chunk_n),
            "size_dist_area_x": ("size_dist_area_bin", area_x),
            "structure_func_x": ("structure_func_bin", lags.astype(np.int64)),
            "sandbox_renyi_x": ("sandbox_renyi_bin", renyi_x_ref),
        },
        coords={"chunk": np.arange(n_chunks)},
        attrs={
            "H": H_VALUE,
            "C1": 0.0,
            "threshold": THRESHOLD,
            "grid_size": N,
            "total_fields": int(total_fields),
            "total_pixels": int(total_fields * N * N),
            "fields_per_chunk": int(fpc),
            "n_chunks": int(n_chunks),
            "renyi_q": RENYI_Q,
        },
    )
    ds.to_netcdf(out_path)
    print(f"[{N}] wrote {out_path}  ({time.time() - t_size:.0f}s total for size)",
          flush=True)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--output-dir", default="output/finite_size")
    parser.add_argument("--results-dir", default="analysis-results/finite_size")
    parser.add_argument("--sizes", type=int, nargs="+", default=SIZES,
                        help=f"Subset of {SIZES}. Default: all.")
    parser.add_argument("--force", action="store_true",
                        help="Recompute even if results .nc already exists.")
    args = parser.parse_args()

    for N in args.sizes:
        if N not in SIZES:
            raise ValueError(f"Size {N} not in {SIZES}")

    os.makedirs(args.results_dir, exist_ok=True)

    for N in args.sizes:
        out_path = os.path.join(args.results_dir, f"{N}.nc")
        if os.path.exists(out_path) and not args.force:
            print(f"[{N}] {out_path} exists, skipping (use --force to redo)",
                  flush=True)
            continue
        fdir = os.path.join(args.output_dir, str(N))
        os.makedirs(fdir, exist_ok=True)
        process_size(N, fdir, args.results_dir)

    print("\nDone.")


if __name__ == "__main__":
    main()
