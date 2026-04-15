"""Plot filled and unfilled individual fractal dimensions for one parameter case."""

import os
import glob
import numpy as np
import matplotlib.pyplot as plt
import objscale

# --- Configuration ---
H = 0.3
C1 = 0.1        # Set C1=0 for fBm, or C1=0.1 with alpha=2 for FIF
alpha = 2     # Only used when C1 > 0
threshold = 1.0

# --- Build file pattern ---
if C1 == 0:
    pattern = f"output/4096/fif_H{H}_C1{C1}_*.npy"
else:
    pattern = f"output/4096/fif_H{H}_alpha{alpha}_C1{C1}_*.npy"

files = sorted(glob.glob(pattern))
if not files:
    raise FileNotFoundError(f"No files matching {pattern}")
print(f"Found {len(files)} files matching {pattern}")

# --- Load and threshold ---
binary_fields = []
for f in files:
    field = np.load(f)
    binary_fields.append((field > threshold).astype(np.float32))
    del field
print(f"Loaded and thresholded {len(binary_fields)} fields")

# --- Compute individual fractal dimensions ---
dim_f, err_f, log_sqrta_f, log_p_f = objscale.individual_fractal_dimension(
    binary_fields, filled=True, return_values=True,
)
dim_uf, err_uf, log_sqrta_uf, log_p_uf = objscale.individual_fractal_dimension(
    binary_fields, filled=False, return_values=True,
)
print(f"Filled:   D = {dim_f:.4f} ± {err_f:.4f}")
print(f"Unfilled: D = {dim_uf:.4f} ± {err_uf:.4f}")

# --- Compute local slopes ---
slope_f = np.diff(log_p_f) / np.diff(log_sqrta_f)
mid_f = 0.5 * (log_sqrta_f[:-1] + log_sqrta_f[1:])

slope_uf = np.diff(log_p_uf) / np.diff(log_sqrta_uf)
mid_uf = 0.5 * (log_sqrta_uf[:-1] + log_sqrta_uf[1:])

# --- Plot ---
COLORS = {
    "filled": "#005F73",    # teal
    "unfilled": "#9B2226",  # dark red
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))

# Left: perimeter vs sqrt(area)
ax1.plot(log_sqrta_f, log_p_f, '-', color=COLORS["filled"], linewidth=1.5,
         label=f"Filled ($D_{{i,f}}$ = {dim_f:.2f})")
ax1.plot(log_sqrta_uf, log_p_uf, '-', color=COLORS["unfilled"], linewidth=1.5,
         label=f"Unfilled ($D_{{i,uf}}$ = {dim_uf:.2f})")
ax1.set_xlabel(r"$\log_{10}\sqrt{a}$", fontsize=11)
ax1.set_ylabel(r"$\log_{10}\langle p \rangle$", fontsize=11)
ax1.legend(fontsize=9, frameon=False)

# Right: local slope
ax2.plot(10**mid_f, slope_f, '-', color=COLORS["filled"], linewidth=1.5,
         label="Filled")
ax2.plot(10**mid_uf, slope_uf, '-', color=COLORS["unfilled"], linewidth=1.5,
         label="Unfilled")
ax2.set_xscale('log')
ax2.set_xlabel(r"$\sqrt{a}$ (pixels)", fontsize=11)
ax2.set_ylabel(r"Local slope $D(a)$", fontsize=11)
ax2.legend(fontsize=9, frameon=False)

# Style conventions
for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9, direction="in")

plt.tight_layout()
os.makedirs("figures", exist_ok=True)

case = f"H{H}_C1{C1}" if C1 == 0 else f"H{H}_alpha{alpha}_C1{C1}"
outpath = f"figures/individual_dimensions_{case}.png"
fig.savefig(outpath, dpi=400, transparent=False, bbox_inches="tight")
print(f"Saved {outpath}")
