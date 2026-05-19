"""generate_exponent_key.py — emit the canonical exponent-key JSON.

Three-way mapping (code name ↔ TeX ↔ English) for every exponent column in the
empirical-relationships analysis. Read by the interactive blog widget so the
plot equations render with mathematical notation and an English caption.

Math strings are TeX without surrounding delimiters — the consumer wraps in
$...$ as needed.
"""

import json
import os

import numpy as np


# ---------------------------------------------------------------------------
# q grids — must match scripts/empirical_relationships.py
# ---------------------------------------------------------------------------

RENYI_QS = np.round(np.arange(0, 5.25, 0.25), 2)        # 21 values
SF_HAAR_QS = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]              # 6 values
K_QS = [2.0, 3.0]


def _q_tag(q):
    """Format q the same way as f'{q:g}' (matches the analysis script)."""
    return f"{q:g}"


# ---------------------------------------------------------------------------
# Build the dict
# ---------------------------------------------------------------------------

key = {}

# Input parameters
key["H"] = {
    "math": "H",
    "description": "Hurst exponent",
    "family": "input",
    "kind": "input",
}
key["C1"] = {
    "math": "C_1",
    "description": "Codimension of the mean (intermittency parameter)",
    "family": "input",
    "kind": "input",
}
key["alpha"] = {
    "math": r"\alpha",
    "description": "Multifractal index (Lévy index)",
    "family": "input",
    "kind": "input",
}

# Theoretical K(q). Classified as `kind: input` because K(q) is computed
# analytically from (C_1, alpha) — it carries no information beyond the
# input parameters, so it groups conceptually with the inputs even though
# it gets its own `family: K` for regression-search purposes.
for q in K_QS:
    qt = _q_tag(q)
    key[f"K_q{qt}"] = {
        "math": f"K({qt})",
        "description": (
            f"Theoretical moment scaling exponent at $q={qt}$ "
            f"(computed from $C_1, \\alpha$)"
        ),
        "family": "K",
        "kind": "input",
    }

# Spectrum
key["beta"] = {
    "math": r"\beta",
    "description": "Spectral slope of the isotropic power spectrum",
    "family": "spectrum",
    "kind": "statistical",
}

# Haar
for q in SF_HAAR_QS:
    qt = _q_tag(q)
    key[f"xi_h_q{qt}"] = {
        "math": rf"\xi_h({qt})",
        "description": f"Order-${qt}$ Haar fluctuation scaling exponent",
        "family": "haar",
        "kind": "statistical",
    }

# Sandbox Rényi — level set
for q in RENYI_QS:
    qt = _q_tag(q)
    key[f"D_sandbox_q{qt}"] = {
        "math": rf"D^{{\mathrm{{lev}}}}_{{{qt},s}}",
        "description": (
            f"Sandbox Rényi dimension of the level set at $q={qt}$"
        ),
        "family": "renyi",
        "kind": "geometrical",
    }

# Sandbox Rényi — exceedance set
for q in RENYI_QS:
    qt = _q_tag(q)
    key[f"D_sandbox_excd_q{qt}"] = {
        "math": rf"D^{{\mathrm{{exc}}}}_{{{qt},s}}",
        "description": (
            f"Sandbox Rényi dimension of the exceedance set at $q={qt}$"
        ),
        "family": "renyi_excd",
        "kind": "geometrical",
    }

# Individual fractal dimensions
IND_VARIANTS = {
    "filled_pa":   (r"D^{p,a}_{i,f}",   "perimeter–area, holes filled"),
    "unfilled_pa": (r"D^{p,a}_{i,uf}",  "perimeter–area, holes not filled"),
    "filled_pw":   (r"D^{p,w}_{i,f}",   "perimeter–width, holes filled"),
    "unfilled_pw": (r"D^{p,w}_{i,uf}",  "perimeter–width, holes not filled"),
    "filled_ph":   (r"D^{p,h}_{i,f}",   "perimeter–height, holes filled"),
    "unfilled_ph": (r"D^{p,h}_{i,uf}",  "perimeter–height, holes not filled"),
}
for code_suffix, (math, words) in IND_VARIANTS.items():
    key[f"D_ind_{code_suffix}"] = {
        "math": math,
        "description": f"Individual fractal dimension ({words})",
        "family": "ind_frac",
        "kind": "geometrical",
    }

# Correlation dimensions (largest cloud)
key["D_corr_filled"] = {
    "math": r"D^{\mathrm{f}}_c",
    "description": "Correlation dimension of the largest cloud, holes filled",
    "family": "corr",
    "kind": "geometrical",
}
key["D_corr_unfilled"] = {
    "math": r"D^{\mathrm{uf}}_c",
    "description": (
        "Correlation dimension of the largest cloud, holes not filled"
    ),
    "family": "corr",
    "kind": "geometrical",
}

# Size distributions
SIZE_DIST_VARIANTS = {
    "area":         (r"\tau_{\mathrm{area}}",   "cloud area"),
    "perim":        (r"\tau_{\mathrm{perim}}",  "cloud summed perimeter"),
    "width":        (r"\tau_{\mathrm{width}}",  "cloud bounding-box width"),
    "nested_perim": (r"\tau_{\mathrm{nested}}", "cloud nested perimeter"),
}
for code_suffix, (math, words) in SIZE_DIST_VARIANTS.items():
    key[f"size_dist_{code_suffix}"] = {
        "math": math,
        "description": f"Size-distribution exponent for {words}",
        "family": "size_dist",
        "kind": "geometrical",
    }


# ---------------------------------------------------------------------------
# Write
# ---------------------------------------------------------------------------

out_dir = "site/too-many-exponents-assets/empirical_relationships"
out_path = os.path.join(out_dir, "exponent_key.json")
os.makedirs(out_dir, exist_ok=True)
with open(out_path, "w") as f:
    json.dump(key, f, indent=2, ensure_ascii=False)

print(f"Wrote {out_path} ({len(key)} entries)")

# Quick family/kind tally for sanity
from collections import Counter
fam_count = Counter(v["family"] for v in key.values())
kind_count = Counter(v["kind"] for v in key.values())
print(f"  by family: {dict(fam_count)}")
print(f"  by kind:   {dict(kind_count)}")
