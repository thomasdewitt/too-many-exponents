# Too Many Exponents

## Plotting Conventions

All plots in this repo follow these conventions:

- **Layout**: 2x1 subplots (side-by-side), `figsize=(9, 4)`
- **DPI**: 400
- **Background**: Transparent (`savefig(..., transparent=True)`)
- **Spines**: Remove top and right spines
- **Colors** (from multifractal-modis-cloud-masks):
  - fBm data: `#005F73` (teal)
  - FIF data: `#9B2226` (dark red)
  - Power spectrum: `#2D6A4F` (dark green)
  - Structure function: `#E07A5F` (terracotta)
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
