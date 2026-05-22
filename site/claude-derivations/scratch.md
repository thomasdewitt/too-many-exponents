# Scratch — algebra, side-checks, and what got punted

## Sign conventions used throughout

Size distributions are reported in the convention
$$n(s)\,ds \propto s^{-(1+\tau)}\,ds, \qquad N(>s)\propto s^{-\tau}.$$
The `size_dist_*` columns in the binary tables store **positive** τ
(verified by reading `scripts/empirical_relationships.py`: counts are
binned in log-spaced bins, so the OLS slope of log(counts-per-log-bin)
vs. log(s) is `-τ`, which the script negates).

Caveat: the *q-pooled* tables (`*_qpooled.bin`) store the **negation** of
that — so for sanity checks I always pull `size_dist_*` from the
non-q-pooled tables and treat them as positive τ.

K(q) is the universal-multifractal moment scaling exponent
$K(q) = \frac{C_1}{\alpha-1}(q^\alpha - q)$, with K(1) = 0.

Hurst convention: $\langle|\Delta F(r)|^q\rangle \propto r^{qH-K(q)}$,
so $\xi_h(q) = qH - K(q)$.

For the individual fractal dim columns:
- `D_ind_filled_pw` = slope of log(perim) vs log(width), filled. = D_i^f.
- `D_ind_filled_pa` = slope of log(perim) vs log(sqrt(area_f)), filled. = D_i^f.
  (objscale uses log(sqrt(a)) on the x-axis, not log(a), so the slope IS the dimension, not D/2.)
- `D_ind_unfilled_pw` = slope of log(summed_perim) vs log(width), unfilled.
  = D_i^{uf}.
- `D_ind_unfilled_pa` = slope of log(summed_perim) vs log(sqrt(area_uf)), unfilled.
  = 2 D_i^{uf} / D_cloudy   (NEW relation; see below)

---

## Derivations that made the final HTML

### 1. Change-of-variable identities

For any two cloud-size metrics related by $s_2 = c s_1^\rho$,
$$\tau_2 = \tau_1 / \rho.$$
Specialised to:
- $\tau_w = 2\tau_a$ (filled, $\rho=2$)
- $\tau_w = D_i^f \tau_n$ (nested perim, $\rho = D_i^f$)
- $\tau_w = D_i^{uf} \tau_p$ (summed perim, $\rho = D_i^{uf}$)
- corollary: $\tau_p/\tau_n = D_i^f/D_i^{uf}$

Numerical check: ratios within 1–3 % across fBm and FIF except at H=1.

### 2. Ensemble dim from size dist

Box-counting gives
$$D_e = \max(D_i^f,\,\tau_w).$$
Self-consistency argument (using $D_e$ in place of $D_i^f$, exploiting
self-similarity of the level set inside one cloud) also recovers
$D_e = \tau_w$ in the small-cloud regime, with no $D_i^f$ needed.

In the small-cloud regime, $D_e = \tau_w = D_i^f \tau_n = 2\tau_a$.

Crossover at $D_i^f = \tau_w \approx (2-H)$, i.e. $H \approx 0.85$ on fBm.

### 3. $D_e = 2 - H$ for fBm

Re-derived in Thomas's appendix; chain consequence: $\tau_w \approx 2-H$,
$\tau_a \approx 1-H/2$.

### 4. Statistical chain

- $\xi_h(q) = qH - K(q)$
- $\beta = 1 + 2H - K(2)$
- $K(2) = 2\xi_h(1) - \xi_h(2)$

### 5. NEW: $D_{cloudy} = 2 D_i^{uf,pw} / D_i^{uf,pa}$

For unfilled clouds, summed perimeter $p_s \sim w^{D_i^{uf}}$ and unfilled
area $a_{uf} \sim w^{D_{cloudy}}$ where $D_{cloudy}$ is the dim of the
cloudy points in one isolated cluster (a fractal generally distinct from
$D_e$). The "pa" slope is over $\log\sqrt{a_{uf}}$, so

$$D_i^{uf,pa} = \frac{2 D_i^{uf,pw}}{D_{cloudy}}.$$

Solved for $D_{cloudy}$ this provides a third dimension measurement from
the same two slopes that were the "muddled mix" the post called out.
Empirically $D_{cloudy} \approx 2$ across the entire 27-case panel
(mean 1.95, std 0.05) — exactly the expected value at the mean threshold
(cloudy points within one cluster cover a 2D region with finite area
fraction).

---

## Algebra that didn't make the cut

### A. Multifractal correction to D_e = 2-H — PUNTED

The box-counting argument for $D_e = 2-H$ uses
$\langle |\Delta F|\rangle \sim \varepsilon^{H-K(1)} = \varepsilon^H$
since $K(1) = 0$. So naively no $K$-correction. Empirically $D_e$ drifts
DOWN by ~0.1 as $C_1$ rises from 0 to 0.2 at fixed H.

The "typical" Hölder exponent (the one with codim 0 in the cascade
codimension function) is $\gamma_\text{typ} = K'(0^+)$. For FIF with $\alpha>1$:

$$K'(q) = \frac{C_1}{\alpha-1}(\alpha q^{\alpha-1} - 1)
   \Rightarrow K'(0^+) = -\frac{C_1}{\alpha-1}.$$

So the typical cascade singularity is $\gamma_\text{typ} = -C_1/(\alpha-1)$ (negative).
Field Hölder exponent at typical point: $h_\text{typ}^F = H + \gamma_\text{typ}$.

Naive: $D_e^\text{typ} = 2 - h_\text{typ}^F = 2 - H + C_1/(\alpha-1)$.

But this would give $D_e$ INCREASING with $C_1$, opposite to what we see.

I think the issue is that the level set is dominated by RARE singular
regions (high cascade values), not typical regions. The correct
codimension calculation needs the threshold-crossing condition averaged
appropriately, which I couldn't reduce cleanly.

### B. Closed form for D_i^f from H — PUNTED

Linear fit on fBm 8192 data: $D_i^f \approx 1.42 - 0.32 H$.
H=0: 1.42, H=0.1: 1.39, H=0.3: 1.34, H=0.5: 1.28, H=0.7: 1.16, H=1.0: 1.12.

Closest simple form: $D_i^f \approx (3-H)/2 = 1.5 - H/2$, but off by 0.08 at H=0
and 0.1 at H=1. Not clean.

Lovejoy 1982's empirical $D_p \approx 4/3 = 1.33$ sits at H ≈ 0.3 in this scale.

Open: what's the closed form?

### C. Renyi q-dependence on FIF level sets — PUNTED

Level set of multifractal is itself multifractal. Renyi $D_q$ drifts by
~0.07 over $q\in[0,5]$ for H=0.3, C1=0.1 FIF. Should be related to
Legendre transform of cascade K(q) projected onto level set support.
Didn't get a clean closed form.

### D. fBm Renyi q-independence

Should be exact for fBm (no MF modulation). Empirical drift of ~0.03–0.05
per unit q is discretization bias. No analytical content.

### E. 2 ξ_h(1) - ξ_h(2) = K(2): mentioned as a tautology that fails in practice

Included in final doc as a noted limitation.

### F. Spectrum from K(2) vs C1

Tried $\beta = 1 + 2H - cC_1$ for fitted $c$. Doesn't work as well as
$\beta = 1 + 2H - K(2)$. Punted.

### G. Unfilled perim-area as mix — RESCUED

Originally punted. Actually has clean derivation:
$D_{cloudy} = 2 D_i^{uf,pw} / D_i^{uf,pa}$. See section 5 above.
Moved into the final doc.

---

## TODO if I had more time

- [ ] Cleaner derivation of $D_e$ multifractal correction. Likely needs
  the **multifractal Korcak's law** — Mandelbrot's argument generalised
  to cascades. Maybe via multifractal cumulant generating function.
- [ ] Closed form for $D_q^\text{lev}(q)$ on FIF level sets in terms of
  $H, C_1, \alpha$.
- [ ] Closed form for $D_i^f$ and $D_i^{uf}$ from $H$ and intermittency
  parameters. Lovejoy's "$4/3$" claim is empirical only.
- [ ] Codimension-corrected $D_e$ for FIF at non-mean threshold —
  should emerge from a multifractal Legendre transform argument
  applied to the level set.
- [ ] Threshold-dependence of $\tau_w$ on FIF: at mean and ±0.5 moment
  thresholds we see small $\tau_w$ drift; predict it from the
  multifractal codimension function.
- [ ] Investigate whether $D_\text{cloudy}$ remains 2 at non-mean
  thresholds for FIF. For very-high thresholds I'd expect the
  exceedance set to become sparse and $D_\text{cloudy} < 2$.

## Things that are basically tautologies

- $\beta = 1 + \xi_h(2)$. Definitional identity once you accept the
  isotropic-2D-spectrum convention. Useful as cross-check and works
  extremely well.
- $\xi_h(q) = qH - K(q)$. True by construction in the FIF model.
- $K(2) - K(1) = 2 \xi_h(1) - \xi_h(2)$. Algebraic rearrangement.
- $D_\text{ind\_filled\_pa} = D_\text{ind\_filled\_pw}$: equal by construction
  because for filled clouds $a_f \sim w^2$, so the regression's
  x-axis $\log\sqrt{a_f}$ is the same as $\log w$.
