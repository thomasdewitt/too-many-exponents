"""Generate 2D aperiodic fBm fields (C1=0) at 8192^2 resolution."""

import os
import time
import numpy as np
import scaleinvariance

scaleinvariance.set_backend('torch')
scaleinvariance.set_device('cuda')
scaleinvariance.set_numerical_precision('float64')

# Grid settings
grid_size = (8192, 8192)
n_realizations = 32

# fBm only: C1=0, alpha irrelevant.
# H=0.1 and H=0.9 added 2026-05-21 to extend the regression-explorer
# "8192 fBm, H sweep" dataset beyond the original 5 H values (0, 0.3,
# 0.5, 0.7, 1). The skip-if-exists block below means the originals
# aren't regenerated.
H_values = [0, 0.1, 0.3, 0.5, 0.7, 0.9, 1]

os.makedirs("output/8192", exist_ok=True)

total_sims = len(H_values) * n_realizations
completed = 0
skipped = 0
t_start = time.time()

for H in H_values:
    for i in range(n_realizations):
        fname = f"output/8192/fif_H{H}_C1{0}_{i:03d}.npy"

        if os.path.exists(fname):
            skipped += 1
            completed += 1
            continue

        t_sim = time.time()

        field = scaleinvariance.fBm_ND_circulant(
            grid_size,
            H=H,
            periodic=False,
        ).astype(np.float32)

        np.save(fname, field)

        completed += 1
        generated = completed - skipped
        elapsed = time.time() - t_start
        per_sim = elapsed / generated if generated > 0 else 0
        remaining = per_sim * (total_sims - completed)
        rem_h, rem_m = divmod(remaining, 3600)
        rem_m, rem_s = divmod(rem_m, 60)
        print(
            f"[{completed}/{total_sims}] {fname}  "
            f"({time.time() - t_sim:.1f}s)  "
            f"ETA: {int(rem_h)}h{int(rem_m):02d}m{int(rem_s):02d}s"
            f"  (skipped {skipped})",
            flush=True,
        )

elapsed = time.time() - t_start
print(f"\nDone. {completed - skipped} generated, {skipped} skipped, in {elapsed/3600:.1f}h.")
