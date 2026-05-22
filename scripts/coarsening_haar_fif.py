"""1D FIF Haar fluctuation at native vs coarsened-from-larger resolutions.

Generates ``N_REAL`` 1D FIF_1D realizations at initial size ``4096 * u`` for
each ``(H, C1, u)`` triple, coarsens by averaging consecutive ``u``-blocks
(float64 accumulator) down to the common length 4096, and accumulates the
Haar fluctuation ``<|Δ_h|^q>`` for ``q`` in :data:`Q_ORDERS`. The Haar
moments are linear in the ensemble mean so per-realization computation +
averaging is exact.

For the blog plot: side-by-side comparison of the scaling function at
four ``u`` values, illustrating how numerical-error in FIF generation
shrinks as the simulation is initially constructed at larger sizes and
then coarsened.

Runs on GPU at float64 (RTX 5080 / torch nightly cu128) — the dominant
u=1024 case generates a 2^22-long FIF in ~17 ms.

Output: ``blog_data/coarsening_haar.json`` keyed by
``H_{H}_C1_{C1}_u_{u}`` with ``lags`` (n_lags,) and ``haar`` (n_q, n_lags).
"""
from __future__ import annotations

import json
import time
from pathlib import Path

import numpy as np
import scaleinvariance

scaleinvariance.set_backend("torch")
scaleinvariance.set_device("cuda")
scaleinvariance.set_numerical_precision("float64")


OUT_DIR = (
    Path(__file__).resolve().parent.parent
    / "site" / "too-many-exponents-assets" / "blog_data"
)

H_VALUES = [0.0, 0.3, 0.7]
U_VALUES = [1, 4, 128, 1024]
C1_VALUES = [0.01, 0.1, 0.3]
Q_ORDERS = np.array([1.0, 2.0, 3.0], dtype=np.float64)
ALPHA = 2.0
FINAL_N = 4096
N_REAL = 4096
LAGS_SPEC = "powers of 1.2"


def coarsen_1d(arr: np.ndarray, u: int) -> np.ndarray:
    """Average u-blocks. float64 accumulator so heavy-tailed FIF values
    don't accumulate float32 round-off."""
    if u == 1:
        return np.ascontiguousarray(arr, dtype=np.float32)
    n_out = arr.size // u
    return (
        arr.astype(np.float64, copy=False)
           .reshape(n_out, u)
           .mean(axis=1)
           .astype(np.float32)
    )


def compute_one_case(H: float, C1: float, u: int) -> tuple[np.ndarray, np.ndarray]:
    """Returns (lags, haar_qbyL) for one (H, C1, u). haar_qbyL has shape
    (n_q, n_lags), averaged over N_REAL realizations."""
    N_init = FINAL_N * u
    haar_acc = None
    lags = None
    t0 = time.time()
    for i in range(N_REAL):
        ts = time.time()
        field = scaleinvariance.FIF_1D(
            N_init, alpha=ALPHA, C1=C1, H=H, periodic=True,
        )
        coarse = coarsen_1d(field, u)
        del field
        lg, hv = scaleinvariance.haar_fluctuation(
            coarse, order=Q_ORDERS, axis=0, lags=LAGS_SPEC,
        )
        if haar_acc is None:
            haar_acc = np.zeros_like(hv, dtype=np.float64)
            lags = np.asarray(lg, dtype=np.float32)
        haar_acc += hv
        if (i + 1) % 16 == 0 or i == 0:
            elapsed = time.time() - t0
            eta = elapsed / (i + 1) * (N_REAL - i - 1)
            print(
                f"    [H={H} C1={C1} u={u:>4d}] {i + 1:3d}/{N_REAL}  "
                f"({time.time() - ts:.2f}s)  ETA {eta:.0f}s",
                flush=True,
            )
    haar_mean = (haar_acc / N_REAL).astype(np.float32)
    return lags, haar_mean


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    cases = {}
    t_total = time.time()
    for H in H_VALUES:
        for C1 in C1_VALUES:
            print(f"\n=== H={H}  C1={C1} ===", flush=True)
            for u in U_VALUES:
                lags, haar = compute_one_case(H, C1, u)
                cases[f"H_{H}_C1_{C1}_u_{u}"] = {
                    "H": H, "C1": C1, "u": u,
                    "lags": lags.tolist(),
                    # haar[q_idx][lag_idx] as nested list for JSON.
                    "haar": haar.tolist(),
                }
    print(f"\nTotal: {(time.time() - t_total)/60:.2f} min", flush=True)

    payload = {
        "attrs": {
            "alpha": ALPHA,
            "final_N": FINAL_N, "n_realizations": N_REAL,
            "H_values": H_VALUES,
            "C1_values": C1_VALUES,
            "u_values": U_VALUES,
            "q_orders": Q_ORDERS.tolist(),
            "lags_spec": LAGS_SPEC,
        },
        "cases": cases,
    }
    out_path = OUT_DIR / "coarsening_haar.json"
    with out_path.open("w") as f:
        json.dump(payload, f, separators=(",", ":"))
    print(f"Wrote {out_path}")


if __name__ == "__main__":
    main()
