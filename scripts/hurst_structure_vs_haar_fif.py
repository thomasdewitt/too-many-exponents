"""Compare structure function vs Haar fluctuation Hurst exponent estimation for FIF fields."""

import glob
import numpy as np
import matplotlib.pyplot as plt
import scaleinvariance
import os

scaleinvariance.set_backend('torch')
scaleinvariance.set_device('cpu')
scaleinvariance.set_numerical_precision('float32')

# --- Parameters ---
H = 0.3
C1 = 0.05
alpha = 2
n_fields = 128  # number of fields to load

# --- Load FIF fields ---
pattern = f"output/4096/fif_H{H}_alpha{alpha}_C1{C1}_*.npy"
files = sorted(glob.glob(pattern))[:n_fields]
if not files:
    raise FileNotFoundError(f"No files matching {pattern}")
print(f"Loading {len(files)} FIF fields from {pattern}...")

# Stack all rows from all fields: each row is one 1D realization
rows = []
for f in files:
    field = np.load(f)
    rows.append(field)
    del field
# Shape: (n_fields, 4096, 4096) -> compute along axis=2 (last axis)
data = np.stack(rows, axis=0)
del rows
print(f"Data shape: {data.shape}")

# Reshape to (n_fields * 4096, 4096) so each row is an independent 1D sample
data_2d = data.reshape(-1, data.shape[-1])
del data
print(f"Reshaped to: {data_2d.shape}")

# --- Compute structure function ---
print("Computing structure function...")
sf_lags, sf_values = scaleinvariance.structure_function_analysis(
    data_2d, order=1, axis=1, lags='powers of 1.05'
)

# --- Compute Haar fluctuation ---
print("Computing Haar fluctuation...")
haar_lags, haar_values = scaleinvariance.haar_fluctuation_analysis(
    data_2d, order=1, axis=1, lags='powers of 1.05'
)
del data_2d

# --- Compute local slopes ---
log_sf_lags = np.log10(sf_lags)
log_sf_vals = np.log10(sf_values)
sf_slope = np.diff(log_sf_vals) / np.diff(log_sf_lags)
sf_lags_mid = 10 ** (0.5 * (log_sf_lags[:-1] + log_sf_lags[1:]))

log_haar_lags = np.log10(haar_lags)
log_haar_vals = np.log10(haar_values)
haar_slope = np.diff(log_haar_vals) / np.diff(log_haar_lags)
haar_lags_mid = 10 ** (0.5 * (log_haar_lags[:-1] + log_haar_lags[1:]))

# --- Plot ---
COLORS = {
    "power_spectrum": "#2D6A4F",
    "structure_function": "#E07A5F",
}

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9, 4))

# Left: scaling functions
ax1.loglog(sf_lags, sf_values, 'o-', color=COLORS["structure_function"],
           markersize=4, linewidth=1.5, label="Structure function")
ax1.loglog(haar_lags, haar_values, 'o-', color=COLORS["power_spectrum"],
           markersize=4, linewidth=1.5, label="Haar fluctuation")
ax1.set_xlabel("Scale", fontsize=11)
ax1.set_ylabel("Scaling function value", fontsize=11)
ax1.legend(fontsize=9, frameon=False)

# Right: local exponents
ax2.plot(sf_lags_mid, sf_slope, 'o-', color=COLORS["structure_function"],
         markersize=4, linewidth=1.5, label="Structure function")
ax2.plot(haar_lags_mid, haar_slope, 'o-', color=COLORS["power_spectrum"],
         markersize=4, linewidth=1.5, label="Haar fluctuation")
ax2.set_xscale('log')
ax2.set_xlabel("Scale", fontsize=11)
ax2.set_ylabel("Exponent", fontsize=11)

ax2.axhline(H, color='black', linewidth=1, linestyle="--", alpha=0.7)
ax2.text(0.97, H, f"$H = {H}$\n",
         transform=ax2.get_yaxis_transform(), ha="right", va="bottom",
         fontsize=8, alpha=0.9)
ax2.set_ylim(0, .6)
ax2.legend(fontsize=9, frameon=False)

for ax in (ax1, ax2):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9, direction="in")

plt.tight_layout()
os.makedirs("figures", exist_ok=True)
fname = f"figures/hurst_sf_vs_haar_fif_H{H}_C1{C1}.png"
fig.savefig(fname, dpi=400, transparent=False, bbox_inches="tight")
print(f"Saved {fname}")
