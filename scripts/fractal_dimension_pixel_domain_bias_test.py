"""Generate 32 fBm fields with H=0 at 8192^2 and plot ensemble box dimension."""

import numpy as np
import matplotlib.pyplot as plt
import scaleinvariance
import objscale
import os
import time

# --- Parameters ---
n_fields = 128
grid_size = (8192, 8192)
H = 0.5
threshold = 0.0  # median for zero-mean fBm
box_sizes = 2 ** np.arange(0, 14)  # 1 to 8192

# --- Generate fBm fields and threshold ---
print(f"Generating {n_fields} fBm fields at {grid_size[0]}^2 with H={H}...")
binary_fields = []
for i in range(n_fields):
    t0 = time.time()
    field = scaleinvariance.fBm_ND_circulant(grid_size, H=H, periodic=False)
    binary = (field > threshold).astype(np.float32)
    binary_fields.append(binary)
    del field
    print(f"  [{i+1}/{n_fields}] {time.time() - t0:.1f}s", flush=True)

# --- Compute ensemble box dimension ---
print("Computing ensemble box dimension...")
dim, err, bs, counts = objscale.ensemble_box_dimension(
    binary_fields,
    set='edge',
    min_box_size=1,
    box_sizes=box_sizes,
    return_values=True,
)
print(f"Box dimension: {dim:.4f} +/- {err:.4f}")


# --- Compute local slope: -dlog N / dlog eps ---
log_eps = np.log10(bs)
log_N = np.log10(counts)
local_slope = -np.diff(log_N) / np.diff(log_eps)
log_eps_mid = 0.5 * (log_eps[:-1] + log_eps[1:])

# --- Plot ---
# Color palette (from multifractal-modis-cloud-masks)
COLORS = {"fBm": "#005F73", "FIF": "#9B2226"}
color = COLORS["fBm"]

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))

# Left: box-counting function N(eps)
ax1.loglog(bs, counts, 'o-', color=color, markersize=4, linewidth=1.5)
ax1.set_xlabel(r"Box size $\varepsilon$", fontsize=11)
ax1.set_ylabel(r"$N(\varepsilon)$", fontsize=11)


# Right: local slope -dlog N / dlog eps
D_theory = 2 - H
ax2.plot(10**log_eps_mid, local_slope, 'o-', color=color, markersize=4, linewidth=1.5)
ax2.set_xscale('log')
ax2.set_xlabel(r"Box size $\varepsilon$", fontsize=11)
ax2.set_ylabel(r"Exponent $= -d\log N / d\log \varepsilon$", fontsize=11)

ax2.axhline(D_theory, color=COLORS["FIF"], linewidth=1, linestyle="--", alpha=0.7)
ax2.text(0.97, D_theory, f"\nTheoretical exponent = {D_theory:.1f}",
         transform=ax2.get_yaxis_transform(), ha="right", va="top",
         fontsize=8, color=COLORS["FIF"], alpha=0.9)

# Apply style conventions
for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9, direction="in")

plt.tight_layout()
os.makedirs("figures", exist_ok=True)
fig.savefig("figures/box_dimension_fbm_H0.png", dpi=400, transparent=True, bbox_inches="tight")
plt.show()
print("Saved figures/box_dimension_fbm_H0.png")
