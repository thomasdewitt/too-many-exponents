"""SF and Haar curves for full 8192² fBm at H=0.3, 0.5, 0.7.

Mirrors hurst_structure_vs_haar_fbm_subsampled.py but on the full 8192
fields (no subsampling), so the figure that compares SF vs Haar in the
*Too many exponents* post has a matching pair of densely-sampled
curves.

The canonical compute_exponents.py uses
    lags = np.unique(np.geomspace(2, N//2, 50).astype(int))
which collapses to roughly dyadic spacing for the Haar curve in the
8192/ outputs (after the int truncation, the np.unique de-duplication,
and whatever scaleinvariance.haar_fluctuation filters internally —
empirically only powers of 2 survive). Using lags="powers of 1.05"
here gives a dense even-spaced geometric progression matching the
subsampled curve.

Per-field loop keeps peak memory near one field (~260 MB) instead of
all 32 in memory at once (~8.6 GB).
"""

from __future__ import annotations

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


OUT_DIR = Path(__file__).resolve().parent.parent / "site" / "too-many-exponents-assets" / "blog_data"
H_VALUES = [0.3, 0.5, 0.7]
N_FIELDS = 32   # matches the count described in the post
LAGS_SPEC = "powers of 1.05"


def _per_field_curves(field: np.ndarray) -> tuple:
    """Run SF and Haar along axis=1 of one 8192² field. Returns
    (sf_lags, sf, haar_lags, haar)."""
    sf_lags, sf = scaleinvariance.structure_function_analysis(
        field, order=1, axis=1, lags=LAGS_SPEC,
    )
    haar_lags, haar = scaleinvariance.haar_fluctuation_analysis(
        field, order=1, axis=1, lags=LAGS_SPEC,
    )
    return sf_lags, sf, haar_lags, haar


def compute_and_save(H: float) -> None:
    pattern = f"output/8192/fif_H{H}_C1{0}_*.npy"
    files = sorted(glob.glob(pattern))[:N_FIELDS]
    if not files:
        print(f"H={H}: no files matching {pattern}, skipping")
        return
    print(f"\n=== H={H}: {len(files)} fields at full 8192² ===")

    sf_acc = haar_acc = None
    sf_lags = haar_lags = None
    t_total = time.time()
    for i, f in enumerate(files):
        t0 = time.time()
        field = np.load(f)
        sl, sv, hl, hv = _per_field_curves(field)
        del field
        if sf_acc is None:
            sf_acc = np.zeros_like(sv, dtype=np.float64)
            haar_acc = np.zeros_like(hv, dtype=np.float64)
            sf_lags, haar_lags = sl, hl
        sf_acc += sv
        haar_acc += hv
        print(f"  [{i + 1:2d}/{len(files)}] {Path(f).name}  "
              f"({time.time() - t0:.1f}s)")

    sf_values = (sf_acc / len(files)).astype(np.float32)
    haar_values = (haar_acc / len(files)).astype(np.float32)
    print(f"  total: {time.time() - t_total:.1f}s   "
          f"sf_lags={len(sf_lags)}, haar_lags={len(haar_lags)}")

    attrs = {
        "H": H, "C1": 0.0, "grid_size": 8192,
        "n_realizations": len(files), "lags_spec": LAGS_SPEC,
    }
    write_arrays_binary(
        {"sf_lags": np.asarray(sf_lags, dtype=np.float32),
         "sf_values": sf_values,
         "haar_lags": np.asarray(haar_lags, dtype=np.float32),
         "haar_values": haar_values},
        attrs, f"hurst_sf_vs_haar_fbm_H{H}", OUT_DIR,
    )
    print(f"  wrote {OUT_DIR}/hurst_sf_vs_haar_fbm_H{H}.{{bin,json}}")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for H in H_VALUES:
        compute_and_save(H)


if __name__ == "__main__":
    main()
