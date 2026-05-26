"""empirical_w_vs_sqrta.py — directly verify the bridge claim
``w ∝ sqrt(a_f)`` for filled clouds (and contrast against unfilled).

For each H ∈ {0.3, 0.5, 0.7}, threshold N_FIELDS realizations of an
8192² fBm ensemble at the field mean (= 0), then for every connected
cloud extract bounding-box width w and area a, both before and after
hole filling. The filled and unfilled populations share widths (filling
holes does not change bounding boxes) but have different areas
(a_f ≥ a). Log-bin by w; emit mean(sqrt(a)) per bin for each
population.

The point of the analysis is the slope of <sqrt(a)> vs w on log-log:

    filled:    sqrt(a_f) ∝ w¹           (the bridge claim)
    unfilled:  sqrt(a) ∝ w^(D_excd/2)   (set fractal dim < 2 when H>0)

so the filled curve should sit on a slope-1 line and the unfilled curve
should sit on a shallower slope.

Outputs per H, written to site/too-many-exponents-assets/8192/, with the
existing per-case .bin + .json layout (Float32 LE, concatenated):

    empirical_w_vs_sqrta_H{H}.bin / .json

Variables (all already log10 so the browser-side log axes can render):
    w_filled_x        log10(w)
    w_filled_y        log10(<sqrt(a_f)>)  per w-bin
    w_unfilled_x      log10(w)
    w_unfilled_y      log10(<sqrt(a)>)    per w-bin
"""

from __future__ import annotations

import glob
import sys
import time
from pathlib import Path

import numpy as np
import objscale

sys.path.insert(0, str(Path(__file__).parent))
from binary_io import write_arrays_binary

# ----------------------------------------------------------------------
# Configuration
# ----------------------------------------------------------------------

REPO = Path(__file__).resolve().parent.parent
OUT_DIR = REPO / "site/too-many-exponents-assets/8192"
H_VALUES = [0.3, 0.5, 0.7]
# Match n_realizations in the canonical 8192 binary tables. The 8192
# directory has many more files for H=0.3, but only the first 32 are used
# by compute_exponents.py (see SIZE_CONFIG in that module).
N_FIELDS = 32
# Smallest cloud area considered (in pixels). Matches the
# objscale.individual_fractal_dimension default; below this clouds are
# small enough that bounding-box and pixel-area metrics are quantised to
# only a few distinct values.
MIN_AREA = 10
# Log-spaced bins along the width axis. Widths range 1..8192, so ~30
# bins gives roughly 5 bins per decade — well below the smallest
# population's count per bin.
N_BINS = 30
# Smallest representable width given the MIN_AREA cut. Any cloud with
# width below this is below the area floor anyway; clamp the bin edges
# to start at this lower limit to avoid empty bins at the low end.
W_MIN = float(np.sqrt(MIN_AREA))


# ----------------------------------------------------------------------
# Per-field cloud-metric extraction
# ----------------------------------------------------------------------

def cloud_metrics(binary_field: np.ndarray):
    """Return (w_uf, a_uf, w_f, a_f) per-cloud arrays for one binary field.

    Unfilled metrics come from ``get_structure_props`` directly; filled
    metrics come from running ``remove_structure_holes`` first. Because
    filling holes never grows nor splits the connected components of the
    outer boundary, the two populations are 1:1 — but we deliberately do
    not align them across (since we bin by w independently).
    """
    arr = binary_field.astype(np.float32)
    x_sizes = np.ones_like(arr, dtype=np.float32)
    y_sizes = np.ones_like(arr, dtype=np.float32)

    # Unfilled: raw connected components.
    _, area_uf, _, width_uf = objscale.get_structure_props(
        arr, x_sizes, y_sizes,
    )
    # Filled: fill holes first, then label.
    arr_filled = objscale.remove_structure_holes(arr).astype(np.float32)
    _, area_f, _, width_f = objscale.get_structure_props(
        arr_filled, x_sizes, y_sizes,
    )

    return width_uf, area_uf, width_f, area_f


# ----------------------------------------------------------------------
# Log binning of mean(sqrt(a)) vs w
# ----------------------------------------------------------------------

def bin_w_vs_sqrta(widths: np.ndarray, areas: np.ndarray,
                   n_bins: int = N_BINS,
                   min_area: float = MIN_AREA):
    """Log-bin widths; return (log10_bin_mid, log10_mean_sqrt_a, counts).

    A bin is dropped (NaN) if it contains fewer than 5 clouds, to keep
    the curve from chasing single-cloud outliers at the high-w end.
    """
    widths = np.asarray(widths, dtype=np.float64)
    areas = np.asarray(areas, dtype=np.float64)
    mask = (areas >= min_area) & (widths > 0) & np.isfinite(widths)
    widths, areas = widths[mask], areas[mask]
    if widths.size == 0:
        return (np.full(n_bins, np.nan), np.full(n_bins, np.nan),
                np.zeros(n_bins, dtype=int))

    sqrt_a = np.sqrt(areas)
    logw = np.log10(widths)
    lo, hi = logw.min(), logw.max()
    edges = np.linspace(lo, hi, n_bins + 1)
    bin_idx = np.clip(np.digitize(logw, edges) - 1, 0, n_bins - 1)

    counts = np.bincount(bin_idx, minlength=n_bins).astype(int)
    sums = np.bincount(bin_idx, weights=sqrt_a, minlength=n_bins)
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_sqrt_a = np.where(counts > 0, sums / np.maximum(counts, 1),
                               np.nan)
        # Drop sparsely-populated bins.
        mean_sqrt_a[counts < 5] = np.nan
        log_mean = np.where(np.isfinite(mean_sqrt_a) & (mean_sqrt_a > 0),
                            np.log10(mean_sqrt_a), np.nan)

    bin_mid = 0.5 * (edges[:-1] + edges[1:])
    return bin_mid, log_mean, counts


# ----------------------------------------------------------------------
# Per-H driver
# ----------------------------------------------------------------------

def compute_and_save(H: float) -> None:
    pattern = str(REPO / f"output/8192/fif_H{H}_C10_*.npy")
    files = sorted(glob.glob(pattern))[:N_FIELDS]
    if not files:
        print(f"H={H}: no files matching {pattern}, skipping")
        return
    print(f"\n=== H={H}: processing {len(files)} realisations ===")

    w_uf_all: list[np.ndarray] = []
    a_uf_all: list[np.ndarray] = []
    w_f_all:  list[np.ndarray] = []
    a_f_all:  list[np.ndarray] = []

    t_start = time.time()
    for i, f in enumerate(files):
        t0 = time.time()
        field = np.load(f)
        # Threshold at the field mean (≈ 0 for fBm; do it numerically so
        # this remains correct if N_FIELDS is later replaced by a
        # multi-threshold variant).
        binary = (field > field.mean()).astype(np.float32)
        del field

        w_uf, a_uf, w_f, a_f = cloud_metrics(binary)
        del binary
        w_uf_all.append(w_uf)
        a_uf_all.append(a_uf)
        w_f_all.append(w_f)
        a_f_all.append(a_f)
        print(f"  [{i+1:>2}/{len(files)}] {Path(f).name}: "
              f"{len(w_uf):>7} unfilled / {len(w_f):>7} filled clouds "
              f"({time.time()-t0:.1f}s)")

    print(f"  total wall time: {time.time()-t_start:.1f}s")

    w_uf = np.concatenate(w_uf_all)
    a_uf = np.concatenate(a_uf_all)
    w_f = np.concatenate(w_f_all)
    a_f = np.concatenate(a_f_all)

    # Bin and store as log10 directly so the JS side can use
    # type:"log" axes against fromLog10(...).
    x_f, y_f, c_f = bin_w_vs_sqrta(w_f, a_f)
    x_uf, y_uf, c_uf = bin_w_vs_sqrta(w_uf, a_uf)

    arrays = {
        "w_filled_x":   x_f,
        "w_filled_y":   y_f,
        "w_filled_n":   c_f.astype(np.float32),
        "w_unfilled_x": x_uf,
        "w_unfilled_y": y_uf,
        "w_unfilled_n": c_uf.astype(np.float32),
    }
    attrs = {
        "H": float(H),
        "C1": 0.0,
        "threshold": "field_mean",
        "grid_size": 8192,
        "n_realizations": len(files),
        "min_area": int(MIN_AREA),
        "n_bins": int(N_BINS),
        "n_clouds_unfilled": int(w_uf.size),
        "n_clouds_filled":   int(w_f.size),
        "description":
            "Direct check of w ∝ sqrt(a_f). Bin-averaged sqrt(a) vs "
            "bounding-box width w for fBm 8192² ensembles, both before "
            "(unfilled) and after (filled) hole filling.",
    }
    stem = f"empirical_w_vs_sqrta_H{H}"
    write_arrays_binary(arrays, attrs, stem, OUT_DIR)
    print(f"  wrote {OUT_DIR}/{stem}.{{bin,json}}  "
          f"({w_f.size} filled / {w_uf.size} unfilled clouds total)")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for H in H_VALUES:
        compute_and_save(H)


if __name__ == "__main__":
    main()
