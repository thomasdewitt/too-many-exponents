"""Compute structure-function and Haar-fluctuation curves for fBm at H=0.3, 0.5, 0.7.

Saves the underlying scaling curves as binary arrays into
site/too-many-exponents-assets/blog_data/ for the interactive plot in
"Too many exponents". Loads raw fBm fields from output/8192/.
"""

import glob
import sys
import time
from pathlib import Path

import numpy as np
import scaleinvariance

sys.path.insert(0, str(Path(__file__).parent))
from binary_io import write_arrays_binary

scaleinvariance.set_backend("torch")
scaleinvariance.set_device("cpu")
scaleinvariance.set_numerical_precision("float32")


OUT_DIR = Path("site/too-many-exponents-assets/blog_data")
H_VALUES = [0.3, 0.5, 0.7]
N_FIELDS = 32
LAGS_SPEC = "powers of 1.05"


def compute_and_save(H: float) -> None:
    pattern = f"output/8192/fif_H{H}_C1{0}_*.npy"
    files = sorted(glob.glob(pattern))[:N_FIELDS]
    if not files:
        print(f"H={H}: no files matching {pattern}, skipping")
        return
    print(f"\n=== H={H}: loading {len(files)} fields ===")
    rows = []
    for f in files:
        rows.append(np.load(f))
    data = np.stack(rows, axis=0)
    del rows
    data_2d = data.reshape(-1, data.shape[-1])
    del data
    print(f"  analysis array shape: {data_2d.shape}")

    t0 = time.time()
    sf_lags, sf_values = scaleinvariance.structure_function_analysis(
        data_2d, order=1, axis=1, lags=LAGS_SPEC,
    )
    print(f"  structure function: {time.time() - t0:.1f}s")

    t0 = time.time()
    haar_lags, haar_values = scaleinvariance.haar_fluctuation_analysis(
        data_2d, order=1, axis=1, lags=LAGS_SPEC,
    )
    print(f"  haar fluctuation:   {time.time() - t0:.1f}s")
    del data_2d

    attrs = {"H": H, "C1": 0.0, "grid_size": 8192,
             "n_realizations": len(files), "lags_spec": LAGS_SPEC}
    write_arrays_binary(
        {"sf_lags": sf_lags, "sf_values": sf_values,
         "haar_lags": haar_lags, "haar_values": haar_values},
        attrs, f"hurst_sf_vs_haar_fbm_H{H}", OUT_DIR,
    )
    print(f"  wrote {OUT_DIR}/hurst_sf_vs_haar_fbm_H{H}.{{bin,json}}")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for H in H_VALUES:
        compute_and_save(H)


if __name__ == "__main__":
    main()
