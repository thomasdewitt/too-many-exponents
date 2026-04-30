# Too Many Exponents

## Plotting Conventions

All plots in this repo follow these conventions:

- **Layout**: 2x1 subplots (side-by-side), `figsize=(9, 4)`
- **DPI**: 400
- **Background**: White (`savefig(..., transparent=False)`)
- **Spines**: Remove top and right spines
- **Colors** — Tropical Contrast Darker palette (single source of truth in `scripts/colors.py`):
  - dark green `#184727` — power spectrum
  - lime `#5BB33E` — Haar fluctuation
  - blue `#3674B3` — fBm / "filled" / case `H0.3_C10`
  - magenta `#B33683` — FIF / "unfilled" / case `H0.3_alpha1.8_C10.05`
  - gold `#B38C34` — structure function
  - For continuous q-coloring (e.g. Rényi families), use `scripts/colors.py:palette_cmap`,
    a `LinearSegmentedColormap` interpolating the five swatches in the order above.
- **Data markers**: `'o'`, `markersize=4`
- **Data lines**: `linewidth=1.5`, solid (`'-'`)
- **Reference/theory lines**: `linewidth=1`, dashed (`'--'`), `alpha=0.7`
- **Connector style**: `'o-'` (markers connected by lines) for most scaling plots
- **Font sizes**: Axis labels 11pt, tick labels 9pt, titles 11pt, legends 9pt
- **Tick direction**: `in`
- **Legend**: `frameon=False`
- **Titles**: No plot titles unless explicitly specified
- **Grid**: Off
- **Save**: `figures/` directory, PNG, `bbox_inches="tight"`
