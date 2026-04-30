"""Test the interior_circles_only T/F flag on sandbox Rényi for fBm.

Companion script to the blog section "An annoying finite-domain
subtlety". Reads the canonical 8192² fBm partition functions from
``analysis-results/8192/H{H}_C10.nc`` (which carry both
``sandbox_renyi_*`` for interior_circles_only=True and
``sandbox_renyi_open_*`` for =False, populated by
``compute_exponents.py``) and plots the local D_q.

Three figures (q=1, q=2, q=3): each is two panels side-by-side. Local
D_q(l) = (q-1)^-1 d log Z_q / d log l, dotted = interior=True, solid =
interior=False. Per-H dashed reference at D = 2 - H.

- Left panel: H=0 (blue), H=0.5 (magenta), H=1 (lime)
- Right panel: H=0.3 (dark_green), H=0.7 (gold)
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr

from colors import PALETTE


Q_VALUES = (1.0, 2.0, 3.0)
YLIM = (0.8, 2.3)

ANALYSIS_DIR = "analysis-results/8192"
FIG_DIR = "figures"

# Per-panel (H, color) lists.
PANELS = [
    [(0.0, PALETTE["blue"]),
     (0.5, PALETTE["magenta"]),
     (1.0, PALETTE["lime"])],
    [(0.3, PALETTE["dark_green"]),
     (0.7, PALETTE["gold"])],
]
H_VALUES = sorted({h for panel in PANELS for h, _ in panel})


def _h_label(H):
    return f"{H:g}"


def canonical_path(H):
    return os.path.join(ANALYSIS_DIR, f"H{_h_label(H)}_C10.nc")


def load_dataset(H):
    return xr.open_dataset(canonical_path(H)).load()


def local_D_q(bins, Z, q):
    """Midpoint log10-log10 finite difference -> local D_q (sandbox sign)."""
    log_x = np.log10(bins.astype(float))
    if abs(q - 1.0) < 1e-10:
        # Z stores per-center mean <log10 M>, slope = +D_1.
        return np.diff(Z) / np.diff(log_x)
    log_y = np.log10(np.where(Z > 0, Z, np.nan))
    slope = np.diff(log_y) / np.diff(log_x)
    return slope / (q - 1.0)


def midpoints(x):
    log_x = np.log10(x.astype(float))
    return 10.0 ** (0.5 * (log_x[:-1] + log_x[1:]))


def plot_q(q, datasets, out_path):
    fig, axes = plt.subplots(1, 2, figsize=(9, 4))
    for ax_idx, (ax, panel) in enumerate(zip(axes, PANELS)):
        for H, color in panel:
            ds = datasets[H]
            curves = [
                (ds["sandbox_renyi_x"].values,
                 ds[f"sandbox_renyi_q{q:g}_y"].values, ":"),
                (ds["sandbox_renyi_open_x"].values,
                 ds[f"sandbox_renyi_open_q{q:g}_y"].values, "-"),
            ]
            for bins, Z, ls in curves:
                D_loc = local_D_q(bins, Z, q)
                ax.plot(midpoints(bins), D_loc, ls,
                        color=color, linewidth=1.5)
            ax.axhline(2.0 - H, linestyle="--", color=color,
                       linewidth=1, alpha=0.7)

        ax.set_xscale("log")
        ax.set_ylim(*YLIM)
        ax.set_xlabel(r"Circle radius $l$", fontsize=11)
        ax.tick_params(direction="in", labelsize=9)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)

        h_handles = [
            plt.Line2D([], [], color=c, linewidth=2, label=fr"$H={H:g}$")
            for H, c in panel
        ]
        leg_h = ax.legend(handles=h_handles, frameon=False, fontsize=9,
                          loc="upper right")
        if ax_idx == 1:
            ls_handles = [
                plt.Line2D([], [], color="0.3", linestyle="-",
                           linewidth=1.5, label="Circle centers unrestricted"),
                plt.Line2D([], [], color="0.3", linestyle=":",
                           linewidth=1.5, label="Circle centers restricted"),
            ]
            ax.legend(handles=ls_handles, frameon=False, fontsize=9,
                      loc="lower right")
            ax.add_artist(leg_h)

    axes[0].set_ylabel(rf"local $D_{{{q:g}}}$", fontsize=11)
    fig.tight_layout()
    os.makedirs(FIG_DIR, exist_ok=True)
    fig.savefig(out_path, dpi=400, bbox_inches="tight", transparent=False)
    plt.close(fig)
    print(f"wrote {out_path}", flush=True)


def main():
    datasets = {H: load_dataset(H) for H in H_VALUES}
    for q in Q_VALUES:
        out = os.path.join(FIG_DIR, f"interior_circles_test_q{q:g}.png")
        plot_q(q, datasets, out)


if __name__ == "__main__":
    main()
