"""Precompute the sidecar JSON for the threshold-Rényi blog plots.

Two panels consume this file:
    (1) spectrum   — D_q vs q for mean-thresholded fields, colored by
                     intermittency (uses only the "mean" threshold).
    (2) exceedance — D_q(threshold) − D_q(p50) vs exceedance fraction, one
                     Hurst value at a time, colored by C₁.

All exponents are reused from the statistical-explorer table
(``empirical_relationships/exponents_pooled.{json,bin}``), which already
contains ``D_sandbox_q{0..5 step 0.25}`` for every (case, threshold) pair.

Exceedance fractions for *percentile* thresholds are exact by definition —
a threshold at the N-th percentile leaves a fraction (1 − N/100) of the
field above it:

    p5  -> 0.95   p20 -> 0.80   p50 -> 0.50   p80 -> 0.20   p95 -> 0.05

The mean threshold ("canonical") equals the median for a zero-mean fBm field
(exceedance 0.50); for multifractals the mean is not the median, but the
exceedance panel anchors on p50, not the mean, so the mean's exceedance is
not used there (the spectrum panel uses only its D_q). Moment-based
(q0.5 / q1.5) thresholds are intentionally omitted — the percentile sweep
gives a cleaner, directly comparable threshold axis.

Output: site/too-many-exponents-assets/blog_data/threshold_renyi.json
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
POOLED_JSON = REPO / "site/too-many-exponents-assets/empirical_relationships/exponents_pooled.json"
POOLED_BIN  = REPO / "site/too-many-exponents-assets/empirical_relationships/exponents_pooled.bin"
OUT_PATH    = REPO / "site/too-many-exponents-assets/blog_data/threshold_renyi.json"

# Stored q values on D_sandbox_q* columns.
Q_VALUES = [round(0.25 * i, 2) for i in range(0, 21)]  # 0, 0.25, …, 5

# Percentile thresholds kept for the plots and their (exact) exceedance
# fractions. The mean ("canonical") is handled separately.
PCTL_EXCEEDANCE = {"p5": 0.95, "p20": 0.80, "p50": 0.50, "p80": 0.20, "p95": 0.05}
TAGS_KEEP = {"canonical", *PCTL_EXCEEDANCE}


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
        raise ValueError(f"unhandled column type: {kind}")

    cols = manifest["columns"]
    table = {name: read_col(col) for name, col in cols.items()}
    return manifest["n_rows"], table


# ---------------------------------------------------------------------------
# K(q) for FIF (Schertzer-Lovejoy universal multifractal).
# ---------------------------------------------------------------------------

def _K(q: float, alpha: float | None, C1: float) -> float:
    if C1 == 0.0 or alpha is None or not np.isfinite(alpha):
        return 0.0
    if abs(alpha - 1.0) < 1e-6:
        return C1 * q * np.log(q)
    return C1 * (q ** alpha - q) / (alpha - 1)


def _split_case_key(case: str) -> tuple[str, str]:
    """(config_key, threshold_tag) from the explorer case label.

    "H0.3_alpha2_C10.05"       -> ("H0.3_alpha2_C10.05", "canonical")
    "H0.3_C10__p80"            -> ("H0.3_C10",           "p80")
    """
    if "__" in case:
        cfg, tag = case.split("__", 1)
        return cfg, tag
    return case, "canonical"


def _qkey(q: float) -> str:
    """Column-name form: integers bare, fractions via %g."""
    return str(int(q)) if q == int(q) else f"{q:g}"


# ---------------------------------------------------------------------------
# Build the output payload.
# ---------------------------------------------------------------------------

def main():
    n_rows, table = _load_pooled()
    case_col = table["case"]
    H_col, C1_col, alpha_col = table["H"], table["C1"], table["alpha"]

    cases: dict[str, dict] = {}
    for i in range(n_rows):
        cfg_key, tag = _split_case_key(case_col[i])
        if tag not in TAGS_KEEP:
            continue  # skip moment-based (q*) and any other variants
        H = float(H_col[i]); C1 = float(C1_col[i]); alpha = float(alpha_col[i])
        is_fbm = (C1 == 0.0)

        if cfg_key not in cases:
            cases[cfg_key] = {
                "key": cfg_key, "H": H, "C1": C1,
                "alpha": None if is_fbm else alpha, "is_fbm": is_fbm,
                "K2": _K(2.0, None if is_fbm else alpha, C1),
                "K3": _K(3.0, None if is_fbm else alpha, C1),
                "thresholds": {},
            }

        Dq = [float(table[f"D_sandbox_q{_qkey(q)}"][i]) for q in Q_VALUES]
        if tag == "canonical":
            name = "mean"
            excd = 0.5 if is_fbm else None   # mean == median only for fBm
        else:
            name = tag
            excd = PCTL_EXCEEDANCE[tag]
        cases[cfg_key]["thresholds"][name] = {
            "tag": tag, "exceedance_fraction": excd, "Dq": Dq,
        }

    # The exceedance panel anchors every curve on the p50 (median) threshold.
    # fBm cases have no separate p50 row — their mean IS the median — so alias
    # p50 := mean (exceedance 0.50) to give the frontend a uniform reference.
    for c in cases.values():
        thr = c["thresholds"]
        if "p50" not in thr and "mean" in thr:
            m = thr["mean"]
            thr["p50"] = {"tag": "p50_is_mean",
                          "exceedance_fraction": 0.5, "Dq": m["Dq"]}

    ordered = sorted(
        cases.values(),
        key=lambda c: (c["H"], c["C1"], c["alpha"] if c["alpha"] is not None else -1),
    )
    payload = {
        "q_values": Q_VALUES,
        "cases": ordered,
        "meta": {
            "source": "exponents_pooled (sandbox Rényi, middle-25% log-x fit)",
            "thresholds": "mean + percentiles p5/p20/p50/p80/p95; "
                          "exceedance fractions exact by definition",
        },
    }
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(payload, separators=(",", ":")))
    print(f"wrote {OUT_PATH}  ({OUT_PATH.stat().st_size/1024:.1f} KiB, "
          f"{len(ordered)} cases)")
    # Quick threshold-coverage report.
    from collections import Counter
    cov = Counter()
    for c in ordered:
        cov[tuple(sorted(c["thresholds"]))] += 1
    for combo, n in cov.items():
        print(f"  {n:2d} cases with thresholds: {combo}")


if __name__ == "__main__":
    main()
