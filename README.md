# Too Many Exponents

Code, data, and figures for the blog post **"Too Many Exponents"** by Thomas D. DeWitt.

The post explores the many scaling exponents used to characterize scale-invariant
fields — fractal dimensions, size-distribution exponents, spectral and moment-scaling
exponents — and the relationships between them. It uses large simulations of
scale-invariant fields (fractional Brownian motion and FIF multifractals) to
measure these exponents, check the relationships, and study how finite resolution and
domain size bias the estimates.

## Layout

- `scripts/` — analysis and figure-generation scripts (Python)
- `analysis-results/` — computed exponent tables (NetCDF)
- `figures/` — generated figures
- `site/` — the post itself (Markdown + HTML) and its data assets

## Setup

Built for Python ≥ 3.10. Dependencies are in `pyproject.toml`; install with
[`uv`](https://github.com/astral-sh/uv):

```bash
uv sync
```

Analysis relies on two of the author's packages,
[`objscale`](https://github.com/thomasdewitt/objscale) and
[`scaleinvariance`](https://github.com/thomasdewitt/scaleinvariance).

## Related publications

- [Toward less subjective metrics for quantifying the shape and organization of clouds](https://acp.copernicus.org/articles/26/6951/2026/)
- [Size-distribution exponents and finite-domain bias](https://acp.copernicus.org/articles/24/8457/2024/)
