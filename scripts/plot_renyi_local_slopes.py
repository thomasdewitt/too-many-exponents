"""Local slopes d log Z_q / d log scale → local D_q for box and sandbox.

Read the 8192^2 fBm Rényi partition functions and plot the local
slope-derived D_q as a function of normalized scale (scale / L, L=8192)
for box (left) and sandbox (right). Both methods compute Rényi dimensions
on the EDGE of the threshold-zero exceedance set, so the theoretical
value is D_q = 2 - H for all q (level set of monofractal fBm).

For q != 1 (any base of log):
    slope(log Z_q vs log r) = (q-1) D_q
For q == 1 the partition function is itself an entropy (objscale stores
log10), so:
    box:     slope(S_1 vs log10 eps) = -D_1
    sandbox: slope(<log10 M> vs log10 r) = +D_1

We compute log10-space midpoint finite differences to get D_q,local.
"""

import os

import matplotlib.pyplot as plt
import numpy as np
import xarray as xr
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize

from colors import palette_cmap


L = 8192
Q_GRID = np.arange(0.0, 5.25, 0.25)
CMAP = palette_cmap  # repo-standard Tropical Contrast Darker

# (H, ylim) pairs to render
CASES = [
    (0.3, (1.2, 2.2)),
    (0.5, (1.0, 2.0)),
]


def _q_label(q):
    return f"q{q:g}"


def local_D_q(x, y, q):
    """Midpoint log10-log10 finite difference -> local D_q."""
    log_x = np.log10(x.astype(float))
    if abs(q - 1.0) < 1e-10:
        # Z_1 already in log10 form (entropy / mean log10 M)
        slope = np.diff(y) / np.diff(log_x)
        return slope  # caller handles sign convention
    log_y = np.log10(y)
    slope = np.diff(log_y) / np.diff(log_x)
    return slope / (q - 1.0)


def midpoints(x):
    log_x = np.log10(x.astype(float))
    return 10.0 ** (0.5 * (log_x[:-1] + log_x[1:]))


def plot_panel(ax, x, ds, prefix, sign_q1, xlabel):
    """sign_q1: +1 for sandbox, -1 for box (entropy convention)."""
    cmap = CMAP
    norm = Normalize(vmin=Q_GRID.min(), vmax=Q_GRID.max())

    x_mid = midpoints(x)

    for q in Q_GRID:
        y = ds[f"{prefix}_{_q_label(q)}_y"].values
        D_loc = local_D_q(x, y, q)
        if abs(q - 1.0) < 1e-10:
            D_loc = sign_q1 * D_loc
        ax.plot(x_mid, D_loc, "-", color=cmap(norm(q)), linewidth=1.2)

    ax.set_xscale("log")
    ax.set_xlabel(xlabel, fontsize=11)
    ax.tick_params(direction="in", labelsize=9)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    return ScalarMappable(norm=norm, cmap=cmap)


def render(H, ylim):
    nc_path = f"analysis-results/8192/H{H}_C10.nc"
    out_path = f"figures/renyi_local_slopes_fbm_H{H}.png"
    D_theory = 2 - H

    ds = xr.open_dataset(nc_path)

    fig, (ax_box, ax_sand) = plt.subplots(1, 2, figsize=(9, 4))

    sm = plot_panel(ax_box, ds["box_renyi_x"].values, ds,
                    prefix="box_renyi", sign_q1=-1,
                    xlabel=r"Box size $\varepsilon$")
    plot_panel(ax_sand, ds["sandbox_renyi_open_x"].values, ds,
               prefix="sandbox_renyi_open", sign_q1=+1,
               xlabel=r"Circle radius $l$")

    for ax in (ax_box, ax_sand):
        ax.axhline(D_theory, linestyle="--", color="0.3",
                   linewidth=1, alpha=0.7)
        ax.set_ylim(*ylim)

    ax_box.set_ylabel(r"local $D_q = d\log Z_q / d\log\varepsilon \,/\,(q-1)$",
                      fontsize=11)
    ax_box.text(0.02, 0.97, "box", transform=ax_box.transAxes,
                fontsize=11, va="top")
    ax_sand.text(0.02, 0.97, "sandbox", transform=ax_sand.transAxes,
                 fontsize=11, va="top")

    fig.subplots_adjust(right=0.88)
    cax = fig.add_axes([0.90, 0.15, 0.015, 0.72])
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("q", fontsize=11)
    cb.ax.tick_params(labelsize=9, direction="in")

    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=400, bbox_inches="tight", transparent=False)
    plt.close(fig)
    print(f"wrote {out_path}")


def main():
    for H, ylim in CASES:
        render(H, ylim)


if __name__ == "__main__":
    main()
