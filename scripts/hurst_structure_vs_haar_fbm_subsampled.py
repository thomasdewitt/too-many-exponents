"""Compute SF and Haar curves for subsampled fBm at H=0.3, 0.5, 0.7.

Loads 8192^2 fBm fields one at a time, subsamples [::8, ::8] to 1024^2,
keeps only the small arrays in memory, then computes structure-function
and Haar-fluctuation curves. Saves the curves as binary arrays into
site/too-many-exponents-assets/blog_data/ for the interactive plot.
"""

import glob
import sys
import time
from pathlib import Path

import numpy as np
import scaleinvariance

sys.path.insert(0, str(Path(__file__).parent))
from binary_io import write_arrays_binary
# Reuse the lag-list recipes from the canonical compute script so the
# subsampled curves use the exact same SF / even-Haar lag spacing.
from compute_exponents import _sf_lags, _haar_lags

scaleinvariance.set_backend("torch")
scaleinvariance.set_device("cpu")
scaleinvariance.set_numerical_precision("float32")


OUT_DIR = Path("site/too-many-exponents-assets/blog_data")
H_VALUES = [0.3, 0.5, 0.7]
N_FIELDS = 256
SUBSAMPLE = 8


def compute_and_save(H: float) -> None:
    pattern = f"output/8192/fif_H{H}_C1{0}_*.npy"
    files = sorted(glob.glob(pattern))[:N_FIELDS]
    if not files:
        print(f"H={H}: no files matching {pattern}, skipping")
        return
    print(f"\n=== H={H}: loading and subsampling {len(files)} fields ===")
    small_fields = []
    for f in files:
        field = np.load(f)
        small_fields.append(field[::SUBSAMPLE, ::SUBSAMPLE].copy())
        del field
    data = np.stack(small_fields, axis=0)
    del small_fields
    data_2d = data.reshape(-1, data.shape[-1])
    del data
    print(f"  analysis array shape: {data_2d.shape}")

    N_grid = data_2d.shape[1]  # = 8192 // SUBSAMPLE
    t0 = time.time()
    sf_lags, sf_values = scaleinvariance.structure_function(
        data_2d, order=1, axis=1, lags=_sf_lags(N_grid),
    )
    print(f"  structure function: {time.time() - t0:.1f}s")

    t0 = time.time()
    haar_lags, haar_values = scaleinvariance.haar_fluctuation(
        data_2d, order=1, axis=1, lags=_haar_lags(N_grid),
    )
    print(f"  haar fluctuation:   {time.time() - t0:.1f}s")
    del data_2d

    attrs = {"H": H, "C1": 0.0, "grid_size": 8192 // SUBSAMPLE,
             "n_realizations": len(files), "subsample_factor": SUBSAMPLE,
             "lags_spec": "even-rounded geomspace (Haar) / int geomspace (SF)"}
    write_arrays_binary(
        {"sf_lags": sf_lags, "sf_values": sf_values,
         "haar_lags": haar_lags, "haar_values": haar_values},
        attrs, f"hurst_sf_vs_haar_fbm_subsampled_H{H}", OUT_DIR,
    )
    print(f"  wrote {OUT_DIR}/hurst_sf_vs_haar_fbm_subsampled_H{H}.{{bin,json}}")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for H in H_VALUES:
        compute_and_save(H)


if __name__ == "__main__":
    main()
