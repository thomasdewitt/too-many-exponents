"""Generate 2D FIF fields across a parameter space and save coarsened arrays."""

import os
import time
import numpy as np
import scaleinvariance

# Grid settings
full_size = (16384, 16384)  # 2^14
coarsen_factor = 4          # 4x4 block averaging -> 4096^2
n_realizations = 128
scaleinvariance.set_numerical_precision('float64')
print('Precision',scaleinvariance.get_numerical_precision())

# Build parameter combos:
# Full alpha sweep for H in {0, 0.3} x C1 in {0.01, 0.1}
# Alpha=2 only for everything else
# Plus extra case: H=0.5, alpha=2, C1=0.1
combos = []

H_values = [0, 0.3, 0.7, 1]
C1_values = [0, 0.03, 0.1,.2]
full_sweep_H = {0, 0.3}
full_sweep_C1 = {0.03,0.1}
alpha_all = [1.3,1.8, 2]

for H in H_values:
    for C1 in C1_values:
        if C1 == 0:
            combos.append((H, 2, 0))  # fBm, alpha irrelevant
        elif H in full_sweep_H and C1 in full_sweep_C1:
            for alpha in alpha_all:
                combos.append((H, alpha, C1))
        else:
            combos.append((H, 2, C1))

# Deduplicate C1=0 (fBm): keep only one per H
seen_fbm = set()
deduped = []
for H, alpha, C1 in combos:
    if C1 == 0:
        if H in seen_fbm:
            continue
        seen_fbm.add(H)
    deduped.append((H, alpha, C1))
combos = deduped

# Extra case
combos.append((0.5, 2, 0.1))

# Special cases: 1024 realizations instead of 128
special_cases = [
    (0.3, 2, 0),      # H=0.3, C1=0 (fBm)
    (0.3, 2, 0.05),   # H=0.3, C1=0.05, alpha=2
    (0.3, 1.8, 0.05), # H=0.3, C1=0.05, alpha=1.8
]
for combo in special_cases:
    if combo not in combos:
        combos.append(combo)
n_real_override = {tuple(c): 1024 for c in special_cases}

os.makedirs("output/4096", exist_ok=True)

total_sims = sum(n_real_override.get(c, n_realizations) for c in combos)
completed = 0
skipped = 0
t_start = time.time()

for H, alpha, C1 in combos:
    combo_n = n_real_override.get((H, alpha, C1), n_realizations)
    print(f"\n=== H={H}, alpha={alpha}, C1={C1} ({combo_n} realizations) ===", flush=True)
    for i in range(combo_n):
            # Build filename
            if C1 == 0:
                fname = f"output/4096/fif_H{H}_C1{C1}_{i:03d}.npy"
            else:
                fname = f"output/4096/fif_H{H}_alpha{alpha}_C1{C1}_{i:03d}.npy"

            # Skip if already exists
            if os.path.exists(fname):
                skipped += 1
                completed += 1
                continue

            t_sim = time.time()

            field = scaleinvariance.FIF_ND(
                full_size,
                alpha=alpha,
                C1=C1,
                H=H,
                periodic=True,
                kernel_construction_method_flux='LS2010',
                kernel_construction_method_observable='spectral',
            )

            # Coarsen by averaging 4x4 blocks: (16384,16384) -> (4096,4096)
            n = coarsen_factor
            coarsened = field.reshape(
                full_size[0] // n, n,
                full_size[1] // n, n,
            ).mean(axis=(1, 3)).astype(np.float32)

            np.save(fname, coarsened)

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
