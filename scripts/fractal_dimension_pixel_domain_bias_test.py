"""Compute ensemble box & correlation dimensions for fBm at H=0.3, 0.5, 0.7.

Saves the underlying curves (eps, N) and (l, C(l)) as binary arrays into
site/too-many-exponents-assets/blog_data/ for the interactive plots in
"Too many exponents". Loads raw fBm fields from output/8192/.
"""

import glob
import sys
from pathlib import Path

import numpy as np
import objscale

sys.path.insert(0, str(Path(__file__).parent))
from binary_io import write_arrays_binary


OUT_DIR = Path("site/too-many-exponents-assets/blog_data")
H_VALUES = [0.3, 0.5, 0.7]
BOX_SIZES = 2 ** np.arange(0, 14)  # 1 to 8192
THRESHOLD = 0.0  # median for zero-mean fBm


def compute_and_save(H: float) -> None:
    pattern = f"output/8192/fif_H{H}_C1{0}_*.npy"
    files = sorted(glob.glob(pattern))
    if not files:
        print(f"H={H}: no files matching {pattern}, skipping")
        return
    print(f"\n=== H={H}: loading {len(files)} fields ===")
    binary_fields = []
    for f in files:
        field = np.load(f)
        binary_fields.append((field > THRESHOLD).astype(np.float32))
        del field

    attrs = {"H": H, "C1": 0.0, "grid_size": 8192,
             "n_realizations": len(files), "threshold": THRESHOLD}

    print(f"  ensemble box dimension...")
    _, _, bs, counts = objscale.ensemble_box_dimension(
        binary_fields, set="edge", min_box_size=1,
        box_sizes=BOX_SIZES, return_values=True,
    )
    write_arrays_binary(
        {"box_sizes": bs, "counts": counts},
        attrs, f"box_dim_pixel_domain_bias_H{H}", OUT_DIR,
    )
    print(f"  wrote {OUT_DIR}/box_dim_pixel_domain_bias_H{H}.{{bin,json}}")

    print(f"  ensemble correlation dimension...")
    _, _, cor_bins, cor_Cl = objscale.ensemble_correlation_dimension(
        binary_fields, minlength=2, maxlength=8192,
        interior_circles_only=False, return_C_l=True,
        point_reduction_factor=10000, nbins=25,
    )
    write_arrays_binary(
        {"lengths": cor_bins, "C_l": cor_Cl},
        attrs, f"correlation_dim_pixel_domain_bias_H{H}", OUT_DIR,
    )
    print(f"  wrote {OUT_DIR}/correlation_dim_pixel_domain_bias_H{H}.{{bin,json}}")

    del binary_fields


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for H in H_VALUES:
        compute_and_save(H)


if __name__ == "__main__":
    main()
