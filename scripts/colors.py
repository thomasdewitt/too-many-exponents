"""Tropical Contrast Darker palette + continuous colormap.

Single source of truth for plot colors in this repo. All figure-producing
scripts should import from here so the palette stays consistent.
"""

from matplotlib.colors import LinearSegmentedColormap


# Tropical Contrast (darker) — five-swatch palette.
PALETTE = {
    "dark_green": "#184727",
    "lime":       "#5BB33E",
    "blue":       "#3674B3",
    "magenta":    "#B33683",
    "gold":       "#B38C34",
}

# Continuous colormap. Lime is dropped to avoid a green-on-green blur in the
# low-q half; lime is still available as a discrete role color (haar).
# Use ``palette_cmap(q_norm)`` where q_norm is in [0, 1].
palette_cmap = LinearSegmentedColormap.from_list(
    "tropical_contrast",
    [PALETTE["dark_green"], PALETTE["blue"],
     PALETTE["magenta"], PALETTE["gold"]],
    N=256,
)

# Role mapping for the recurring categorical plot types in this repo.
# Replaces the old teal/dark-red/dark-green/terracotta scheme.
ROLE = {
    "fBm":                PALETTE["blue"],
    "FIF":                PALETTE["magenta"],
    "power_spectrum":     PALETTE["dark_green"],
    "structure_function": PALETTE["gold"],
    "haar":               PALETTE["lime"],
    # individual_dimension_comparison.py
    "filled":             PALETTE["blue"],
    "unfilled":           PALETTE["magenta"],
    # plot_bootstrap_uncertainty.py — three multifractal cases.
    "H0.3_C10":              PALETTE["blue"],
    "H0.3_alpha1.8_C10.05":  PALETTE["magenta"],
    "H0.3_alpha2_C10.05":    PALETTE["dark_green"],
}
