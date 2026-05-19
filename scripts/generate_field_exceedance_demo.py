"""Field → exceedance set → connected components demo for the blog post.

Produces a small (256x256) FIF realization and the binary data needed by
the three-button interactive figure that illustrates the
"progression from field to exceedance set to individual clouds" in the
*Too many exponents* post.

Parameters
----------
- 256 x 256 grid, periodic
- H = 0.4, C1 = 0.05, alpha = 1.9
- threshold = 1.0 (FIF flux fields have unit mean by construction)
- 4-connectivity for connected-component labelling, matching the
  "connected when adjacent" rule discussed in the post.

Outputs
-------
``site/too-many-exponents-assets/256/field_demo.{bin,json}`` — three
flat Float32 arrays plus a small attrs block, layout matching the rest
of the site (see ``binary_io.write_arrays_binary``).

Components are shuffled onto a small set of color slots (default 24) so
that the JS side can render each component in a visually distinct color
without needing to know the component count at render time.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import scaleinvariance
from scipy import ndimage

from binary_io import write_arrays_binary

SEED = 7
N = 1024
H = 0.4
C1 = 0.05
ALPHA = 1.9
THRESHOLD = 1.0

# Number of distinct hues the JS side cycles through for distinguishing
# connected components. With ~hundreds of components in a 256^2 mask the
# wheel will wrap many times — the random slot assignment below makes
# spatial collisions between same-color components rare.
N_COLORS = 24

HERE = Path(__file__).resolve().parent
OUT_DIR = HERE.parent / "site" / "too-many-exponents-assets" / f"{N}"


def main() -> None:
    scaleinvariance.set_numerical_precision("float64")

    # scaleinvariance uses numpy's global RNG under the hood — seeding here
    # makes the figure reproducible across reruns.
    np.random.seed(SEED)
    field = scaleinvariance.FIF_ND(
        (N, N),
        alpha=ALPHA,
        C1=C1,
        H=H,
        periodic=True,
        kernel_construction_method_flux="LS2010",
        kernel_construction_method_observable="spectral",
    ).astype(np.float32)

    mask = (field > THRESHOLD).astype(np.uint8)

    # Default scipy structure = 4-connectivity in 2D (no diagonals).
    labels, n_components = ndimage.label(mask)

    # Distribute component IDs onto color slots uniformly (round-robin),
    # then shuffle the slot order so that adjacent label IDs land on
    # different colors. Background (label 0) keeps slot 0.
    rng = np.random.default_rng(SEED)
    n_repeat = int(np.ceil(n_components / N_COLORS))
    fg_slots = np.tile(np.arange(1, N_COLORS + 1), n_repeat)[:n_components]
    rng.shuffle(fg_slots)
    slot_lookup = np.zeros(n_components + 1, dtype=np.int32)
    slot_lookup[1:] = fg_slots
    color_idx = slot_lookup[labels].astype(np.float32)

    write_arrays_binary(
        arrays={
            "field": field,
            "mask": mask.astype(np.float32),
            "color_idx": color_idx,
        },
        attrs={
            "H": H,
            "alpha": ALPHA,
            "C1": C1,
            "threshold": THRESHOLD,
            "size": N,
            "n_components": int(n_components),
            "n_colors": N_COLORS,
            "field_min": float(field.min()),
            "field_max": float(field.max()),
        },
        stem="field_demo",
        out_dir=OUT_DIR,
    )

    print(f"Wrote {OUT_DIR}/field_demo.{{bin,json}}")
    print(
        f"  field range = [{field.min():.3f}, {field.max():.3f}], "
        f"mean = {field.mean():.3f}"
    )
    print(
        f"  threshold = {THRESHOLD}: "
        f"{mask.sum()} / {N*N} pixels above ({100*mask.mean():.1f}%), "
        f"{n_components} connected components."
    )


if __name__ == "__main__":
    main()
