"""Numerical sanity checks for the derivations in index.html.

This reads only the compact exponent tables in
site/too-many-exponents-assets/empirical_relationships. It does not read the
raw field arrays.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np


ROOT = (
    Path(__file__).resolve().parent.parent
    / "too-many-exponents-assets"
    / "empirical_relationships"
)


DTYPES = {
    "float32": np.float32,
    "uint8": np.uint8,
    "uint32": np.uint32,
}


def load_table(stem: str) -> dict[str, np.ndarray]:
    """Load one .json/.bin table pair into a dict of numpy arrays."""
    manifest = json.loads((ROOT / f"{stem}.json").read_text())
    raw = (ROOT / f"{stem}.bin").read_bytes()
    table: dict[str, np.ndarray] = {}

    for name, col in manifest["columns"].items():
        dtype = DTYPES[col["dtype"]]
        arr = np.frombuffer(
            raw,
            dtype=np.dtype(dtype).newbyteorder("<"),
            count=col["length"],
            offset=col["byte_offset"],
        ).copy()
        if col["type"] == "categorical":
            cats = col["categories"]
            table[name] = np.array([cats[int(i)] for i in arr], dtype=object)
        elif col["type"] == "bool":
            table[name] = arr.astype(bool)
        else:
            table[name] = arr.astype(float)
    return table


def err_stats(target: np.ndarray, pred: np.ndarray, mask: np.ndarray) -> str:
    sel = mask & np.isfinite(target) & np.isfinite(pred)
    err = pred[sel] - target[sel]
    return (
        f"n={int(sel.sum())}, "
        f"MAE={np.mean(np.abs(err)):.3f}, "
        f"bias={np.mean(err):+.3f}, "
        f"maxabs={np.max(np.abs(err)):.3f}"
    )


def size_distribution_checks(stem: str, label: str) -> None:
    t = load_table(stem)
    finite = np.isfinite(t["size_dist_nested_perim"])
    targets = {
        "D_0 level": t["D_sandbox_q0"],
        "D_2 level": t["D_sandbox_q2"],
    }
    preds = {
        "max(D_f, D_f tau_nested)": np.maximum(
            t["D_ind_filled_pw"],
            t["D_ind_filled_pw"] * t["size_dist_nested_perim"],
        ),
        "max(D_uf, D_uf tau_perim)": np.maximum(
            t["D_ind_unfilled_pw"],
            t["D_ind_unfilled_pw"] * t["size_dist_perim"],
        ),
        "max(D_uf, tau_width)": np.maximum(
            t["D_ind_unfilled_pw"],
            t["size_dist_width"],
        ),
        "max(D_f, 2 tau_area)": np.maximum(
            t["D_ind_filled_pw"],
            2 * t["size_dist_area"],
        ),
    }

    print(f"\n{label} ({stem})")
    for target_name, target in targets.items():
        print(f"  target: {target_name}")
        for pred_name, pred in preds.items():
            print(f"    {pred_name}: {err_stats(target, pred, finite)}")


def statistical_checks(stem: str, label: str) -> None:
    t = load_table(stem)
    h_lt_1 = np.isfinite(t["beta"]) & (t["H"] < 0.999)
    checks = {
        "beta - (1 + xi_2)": t["beta"] - (1 + t["xi_h_q2"]),
        "xi_1 - H": t["xi_h_q1"] - t["H"],
        "xi_2 - (2H - K_2)": t["xi_h_q2"] - (2 * t["H"] - t["K_q2"]),
    }
    print(f"\n{label} statistical checks ({stem}, H < 1)")
    for name, err in checks.items():
        sel = h_lt_1 & np.isfinite(err)
        print(
            f"  {name}: n={int(sel.sum())}, "
            f"MAE={np.mean(np.abs(err[sel])):.3f}, "
            f"bias={np.mean(err[sel]):+.3f}, "
            f"maxabs={np.max(np.abs(err[sel])):.3f}"
        )


def qpooled_statistical_checks(stem: str, label: str) -> None:
    """Repeat the moment-scaling checks from q-pooled tables."""
    t = load_table(stem)
    h_lt_1 = np.isfinite(t["xi_h"]) & (t["H"] < 0.999)
    err_all = t["xi_h"] - (t["q"] * t["H"] - t["K"])
    q1 = h_lt_1 & np.isclose(t["q"], 1.0)
    q2 = h_lt_1 & np.isclose(t["q"], 2.0)
    print(f"\n{label} q-pooled statistical checks ({stem}, H < 1)")
    for name, err, sel in [
        ("xi_q - (qH - K(q)), all q", err_all, h_lt_1),
        ("xi_1 - H", t["xi_h"] - t["H"], q1),
        ("beta - (1 + xi_2)", t["beta"] - (1 + t["xi_h"]), q2),
    ]:
        sel = sel & np.isfinite(err)
        print(
            f"  {name}: n={int(sel.sum())}, "
            f"MAE={np.mean(np.abs(err[sel])):.3f}, "
            f"bias={np.mean(err[sel]):+.3f}, "
            f"maxabs={np.max(np.abs(err[sel])):.3f}"
        )


def gaussian_loop_closure_checks(stem: str, label: str) -> None:
    """Check Gaussian self-affine contour-loop closure formulas."""
    t = load_table(stem)
    is_fbm = (
        (t["C1"] == 0)
        & np.isfinite(t["size_dist_nested_perim"])
        & np.isfinite(t["D_ind_filled_pw"])
    )
    if "threshold_tag" in t:
        canonical = is_fbm & (t["threshold_tag"] == "canonical")
        masks = [("canonical", canonical), ("all thresholds", is_fbm)]
    else:
        masks = [("canonical", is_fbm)]

    h = t["H"]
    pred_di = (3 - h) / 2
    pred_tau_nested = (4 - 2 * h) / (3 - h)
    pred_tau_area = (2 - h) / 2
    pred_tau_width = 2 - h

    print(f"\n{label} Gaussian contour-loop closure ({stem})")
    checks = [
        ("D_ind_filled_pw - (3-H)/2", t["D_ind_filled_pw"] - pred_di),
        ("D_ind_filled_pa - (3-H)/2", t["D_ind_filled_pa"] - pred_di),
        (
            "tau_nested - (4-2H)/(3-H)",
            t["size_dist_nested_perim"] - pred_tau_nested,
        ),
        ("tau_width - (2-H)", t["size_dist_width"] - pred_tau_width),
        ("tau_area - (2-H)/2", t["size_dist_area"] - pred_tau_area),
    ]
    for mask_name, mask in masks:
        print(f"  {mask_name}: n={int(mask.sum())}")
        for name, err in checks:
            sel = mask & np.isfinite(err)
            print(
                f"    {name}: MAE={np.mean(np.abs(err[sel])):.3f}, "
                f"bias={np.mean(err[sel]):+.3f}, "
                f"maxabs={np.max(np.abs(err[sel])):.3f}"
            )


def fbm_rows() -> None:
    t = load_table("exponents_fbm_8192_canonical")
    print("\n8192 fBm row checks")
    cols = [
        "H",
        "D_sandbox_q2",
        "D_ind_filled_pw",
        "size_dist_nested_perim",
        "size_dist_width",
        "size_dist_area",
    ]
    header = "case " + " ".join(cols) + " pred_nested pred_width pred_area"
    print("  " + header)
    for i, case in enumerate(t["case"]):
        if not np.isfinite(t["size_dist_nested_perim"][i]):
            continue
        pred_nested = max(
            t["D_ind_filled_pw"][i],
            t["D_ind_filled_pw"][i] * t["size_dist_nested_perim"][i],
        )
        pred_width = max(t["D_ind_unfilled_pw"][i], t["size_dist_width"][i])
        pred_area = max(t["D_ind_filled_pw"][i], 2 * t["size_dist_area"][i])
        vals = " ".join(f"{t[c][i]:.3f}" for c in cols)
        print(f"  {case} {vals} {pred_nested:.3f} {pred_width:.3f} {pred_area:.3f}")


if __name__ == "__main__":
    fbm_rows()
    size_distribution_checks("exponents_fbm_8192_canonical", "8192 fBm")
    size_distribution_checks("exponents_canonical", "4096 canonical")
    size_distribution_checks("exponents_pooled", "4096 pooled thresholds")
    statistical_checks("exponents_canonical", "4096 canonical")
    statistical_checks("exponents_fbm_8192_canonical", "8192 fBm")
    qpooled_statistical_checks("exponents_canonical_qpooled", "4096 canonical")
    qpooled_statistical_checks(
        "exponents_fbm_8192_canonical_qpooled",
        "8192 fBm canonical",
    )
    gaussian_loop_closure_checks("exponents_fbm_8192_canonical", "8192 fBm")
    gaussian_loop_closure_checks("exponents_pooled", "4096 pooled")
