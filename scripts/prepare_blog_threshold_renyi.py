"""Precompute the sidecar JSON for the threshold-Rényi blog plot.

The plot shows two panels:
    (1) D_q vs q for mean-thresholded fields, colored by intermittency
    (2) D_q vs exceedance fraction at fixed q, three points per case

Exponents are reused from the statistical-explorer table
(``empirical_relationships/exponents_pooled.{json,bin}``), which already
contains ``D_sandbox_q{0..5 step 0.25}`` for every (case, threshold)
pair. The only new quantity is the exceedance fraction:

    fBm with percentile thresholds:  analytic
        "canonical" (mean of a zero-mean Gaussian) ->  0.50
        "p20" (threshold at 20th percentile)       ->  0.80
        "p80"                                       ->  0.20
    FIF with moment-based thresholds: empirical
        load N_REAL_FIF raw realizations from output/4096/, compute
        fraction of pixels above the per-case threshold attribute, mean.

Output: site/too-many-exponents-assets/blog_data/threshold_renyi.json
"""

from __future__ import annotations

import json
import os
import sys
import time
from pathlib import Path

import numpy as np

try:
    import netCDF4 as nc
except ImportError as e:  # pragma: no cover
    sys.exit("netCDF4 required. Try: uv run --with netCDF4 python " + __file__)

REPO = Path(__file__).resolve().parent.parent
POOLED_JSON = REPO / "site/too-many-exponents-assets/empirical_relationships/exponents_pooled.json"
POOLED_BIN  = REPO / "site/too-many-exponents-assets/empirical_relationships/exponents_pooled.bin"
NC_DIR      = REPO / "analysis-results/4096"
NPY_DIR     = REPO / "output/4096"
OUT_PATH    = REPO / "site/too-many-exponents-assets/blog_data/threshold_renyi.json"

# Number of raw realizations to integrate over per FIF case. With 4096^2
# pixels per realization, 30 realizations gives ~5e8 samples and roughly
# 5e-5 precision on the exceedance fraction — plenty for the plot.
N_REAL_FIF = 30

# Stored q values on D_sandbox_q* columns.
Q_VALUES = [round(0.25 * i, 2) for i in range(0, 21)]  # 0, 0.25, …, 5


# ---------------------------------------------------------------------------
# Read the pooled-exponents table (binary-backed JSON manifest).
# ---------------------------------------------------------------------------

def _load_pooled():
    manifest = json.loads(POOLED_JSON.read_text())
    buf = POOLED_BIN.read_bytes()

    def read_col(col):
        kind = col["type"]
        if kind == "categorical":
            codes = np.frombuffer(buf, dtype=col["dtype"],
                                  count=col["length"], offset=col["byte_offset"])
            return [col["categories"][i] for i in codes]
        elif kind == "numeric":
            return np.frombuffer(buf, dtype=col["dtype"],
                                 count=col["length"], offset=col["byte_offset"])
        else:
            raise ValueError(f"unhandled column type: {kind}")

    cols = manifest["columns"]
    n = manifest["n_rows"]
    table = {name: read_col(col) for name, col in cols.items()}
    return n, table


# ---------------------------------------------------------------------------
# Exceedance-fraction computation.
# ---------------------------------------------------------------------------

def _fBm_exceedance_fraction(threshold_tag: str) -> float:
    """Analytic exceedance fractions for fBm threshold variants."""
    if threshold_tag == "canonical":
        return 0.5                 # zero-mean Gaussian, threshold = mean
    if threshold_tag == "p20":
        return 0.80                # threshold at 20th percentile
    if threshold_tag == "p80":
        return 0.20                # threshold at 80th percentile
    raise ValueError(f"unknown fBm threshold tag: {threshold_tag}")


def _fif_threshold_value(case_key: str, threshold_tag: str) -> float:
    """Read the stored threshold attribute from the matching .nc file."""
    if threshold_tag == "canonical":
        nc_name = f"{case_key}.nc"
    elif threshold_tag == "q0.5":
        nc_name = f"{case_key}_mt_q0.5.nc"
    elif threshold_tag == "q1.5":
        nc_name = f"{case_key}_mt_q1.5.nc"
    else:
        raise ValueError(f"unknown FIF threshold tag: {threshold_tag}")
    with nc.Dataset(NC_DIR / nc_name) as ds:
        return float(ds.threshold)


def _fif_realization_paths(case_key: str) -> list[Path]:
    """Locate raw .npy realizations for a FIF case.

    Naming convention from scripts/generate_fif_4096.py:
        fif_H{H}_alpha{alpha}_C1{C1}_{i:03d}.npy   (FIF cases, C1>0)
        fif_H{H}_C1{C1}_{i:03d}.npy                (fBm cases, C1==0)
    """
    parts = case_key.split("_")
    # All case_key formats begin with "H{value}".  Parse out H/alpha/C1.
    H_part = parts[0]              # e.g., "H0.3"
    H_str = H_part[1:]
    alpha_str = None
    C1_str = None
    for p in parts[1:]:
        if p.startswith("alpha"):
            alpha_str = p[len("alpha"):]
        elif p.startswith("C1"):
            C1_str = p[len("C1"):]
    H = float(H_str)
    C1 = float(C1_str) if C1_str is not None else 0.0
    if alpha_str is None:
        # fBm: scripts/generate_fif_4096.py stored these as fif_H{H}_C10_{i}.npy
        prefix = f"fif_H{H}_C1{C1}_"
    else:
        prefix = f"fif_H{H}_alpha{alpha_str}_C1{C1}_"
    return sorted(NPY_DIR.glob(prefix + "*.npy"))


def _fif_exceedance_fraction(case_key: str, threshold: float) -> float:
    """Mean fraction of pixels strictly above the threshold across the
    first N_REAL_FIF raw realizations of this case."""
    paths = _fif_realization_paths(case_key)[:N_REAL_FIF]
    if not paths:
        raise FileNotFoundError(f"no raw fields for {case_key} in {NPY_DIR}")
    total_above = 0
    total_pixels = 0
    for p in paths:
        a = np.load(p, mmap_mode="r")
        # Cast to float64 accumulator-side via .mean(dtype=float64). The
        # fields here are 4096^2 float32 (~16e6 pixels) — the magnitudes
        # are O(1) and we're just counting a boolean, so float32 sum
        # accumulator drift isn't a risk here. Boolean counts use int64.
        n_above = int(np.sum(np.asarray(a) > threshold, dtype=np.int64))
        total_above  += n_above
        total_pixels += a.size
    return total_above / total_pixels


# ---------------------------------------------------------------------------
# K(q) for FIF (Schertzer-Lovejoy universal multifractal).
# ---------------------------------------------------------------------------

def _K(q: float, alpha: float | None, C1: float) -> float:
    if C1 == 0.0:
        return 0.0
    if alpha is None or not np.isfinite(alpha):
        return 0.0
    if abs(alpha - 1.0) < 1e-6:
        return C1 * q * np.log(q)
    return C1 * (q ** alpha - q) / (alpha - 1)


# ---------------------------------------------------------------------------
# Build the output payload.
# ---------------------------------------------------------------------------

def _split_case_key(case: str) -> tuple[str, str]:
    """Return (config_key, threshold_tag) from the explorer case label.

    Examples:
        "H0.3_alpha2_C10.05"          -> ("H0.3_alpha2_C10.05", "canonical")
        "H0.3_alpha2_C10.05__q0.5"    -> ("H0.3_alpha2_C10.05", "q0.5")
        "H0.3_C10__p80"               -> ("H0.3_C10",           "p80")
    """
    if "__" in case:
        cfg, tag = case.split("__", 1)
        return cfg, tag
    return case, "canonical"


def main():
    n_rows, table = _load_pooled()
    case_col = table["case"]
    thr_col = table["threshold_tag"]
    H_col = table["H"]
    C1_col = table["C1"]
    alpha_col = table["alpha"]

    # Map config_key -> dict of threshold_tag -> {Dq, exceedance_fraction, ...}
    cases: dict[str, dict] = {}

    # Cache exceedance fractions for FIF since they only depend on
    # (alpha, C1, threshold) and not on H — but a few cases reuse the
    # same params and the empirical computation is the bulk of runtime.
    fif_excd_cache: dict[tuple, float] = {}

    t0 = time.time()
    for i in range(n_rows):
        case_full = case_col[i]
        cfg_key, tag = _split_case_key(case_full)
        H = float(H_col[i])
        C1 = float(C1_col[i])
        alpha = float(alpha_col[i])
        is_fbm = (C1 == 0.0)

        if cfg_key not in cases:
            cases[cfg_key] = {
                "key": cfg_key,
                "H": H,
                "C1": C1,
                "alpha": None if is_fbm else alpha,
                "is_fbm": is_fbm,
                "K2": _K(2.0, None if is_fbm else alpha, C1),
                "K3": _K(3.0, None if is_fbm else alpha, C1),
                "thresholds": {},
            }

        # D_q for q = 0, 0.25, …, 5 from the pre-fit table.
        Dq = [float(table[f"D_sandbox_q{_qkey(q)}"][i]) for q in Q_VALUES]

        # Exceedance fraction
        if is_fbm:
            excd = _fBm_exceedance_fraction(tag)
        else:
            thr_val = _fif_threshold_value(cfg_key, tag)
            cache_key = (round(alpha, 6), round(C1, 6), tag)
            if cache_key not in fif_excd_cache:
                fif_excd_cache[cache_key] = _fif_exceedance_fraction(cfg_key, thr_val)
                dt = time.time() - t0
                print(f"  [{dt:5.1f}s] {cfg_key} ({tag}): threshold={thr_val:.5g}, "
                      f"exceedance_fraction={fif_excd_cache[cache_key]:.6f}",
                      flush=True)
            excd = fif_excd_cache[cache_key]

        cases[cfg_key]["thresholds"][_threshold_role(tag)] = {
            "tag": tag,
            "exceedance_fraction": excd,
            "Dq": Dq,
        }

    # Output: stable case ordering (intermittency-asc within H-asc; fBm
    # first). Frontend can re-sort if it wants.
    ordered = sorted(
        cases.values(),
        key=lambda c: (c["H"], c["C1"], c["alpha"] if c["alpha"] is not None else -1),
    )
    payload = {
        "q_values": Q_VALUES,
        "cases": ordered,
        "meta": {
            "source": "exponents_pooled (sandbox Rényi, middle-25% log-x fit)",
            "n_realizations_fif_excd": N_REAL_FIF,
        },
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, separators=(",", ":")))
    print(f"\nwrote {OUT_PATH}  ({OUT_PATH.stat().st_size/1024:.1f} KiB, "
          f"{len(ordered)} cases, total {time.time()-t0:.1f}s)")


def _qkey(q: float) -> str:
    """The string used in column names: integers are bare, halves have '.5'."""
    if q == int(q):
        return str(int(q))
    return f"{q:g}"


def _threshold_role(tag: str) -> str:
    """Unify fBm/FIF threshold tags into low/mean/high."""
    if tag == "canonical":
        return "mean"
    if tag in ("p20", "q0.5"):
        return "low"      # threshold below mean -> larger exceedance set
    if tag in ("p80", "q1.5"):
        return "high"     # threshold above mean -> smaller exceedance set
    raise ValueError(f"unknown threshold tag: {tag!r}")


if __name__ == "__main__":
    main()
