# Scratch notes for exponent derivations

These are working notes and items I intentionally left out of the polished
HTML or relegated to open questions.

## Core derivation

Let `ell` be a linear size, `s ~ ell^chi`, and

```text
n_s(s) ds ~ s^(-1 - tau_s) ds.
```

Then

```text
n_ell(ell) d ell = n_s(s) ds
                 ~ ell^(-chi(1 + tau_s)) ell^(chi - 1) d ell
                 ~ ell^(-1 - chi tau_s) d ell.
```

So the linear-size distribution exponent is

```text
tau_ell = chi tau_s.
```

For individual components with box dimension `D_i`,

```text
N_i(eps | ell) ~ (ell / eps)^D_i
```

for `eps << ell`. The ensemble cover count is

```text
N_e(eps) ~ int_eps^L n_ell(ell) (ell / eps)^D_i d ell
         ~ eps^(-D_i) int_eps^L ell^(D_i - 1 - tau_ell) d ell.
```

Cases:

```text
tau_ell < D_i: upper cutoff dominates, D_e = D_i.
tau_ell = D_i: log correction, D_e = D_i.
tau_ell > D_i: lower cutoff dominates, D_e = tau_ell.
```

Therefore

```text
D_e = max(D_i, chi tau_s).
```

The simple product relation with nested perimeter is the `chi = D_i` and
`tau_nested > 1` case:

```text
D_e = D_i tau_nested.
```

## Size-metric dictionary

Width:

```text
chi = 1
D_e = max(D_i, tau_width)
```

Filled area:

```text
chi = 2
D_e = max(D_i, 2 tau_area_filled)
```

Unfilled area:

```text
a ~ ell^D_m
D_e = max(D_i, D_m tau_area)
```

Nested perimeter:

```text
p_nested ~ ell^D_f
D_e = max(D_f, D_f tau_nested)
```

Summed perimeter:

```text
p_summed ~ ell^D_uf
D_e = max(D_uf, D_uf tau_perim)
```

These imply, in the small-component-dominated regime,

```text
tau_width = D_f tau_nested = D_uf tau_perim = D_m tau_area = D_e.
```

## Numerical sanity checks

Script:

```bash
python site/gpt-derivations/check_relationships.py
```

Notable output from the 8192 fBm canonical table:

```text
target D_2 level:
  max(D_f, D_f tau_nested): MAE 0.038
  max(D_uf, D_uf tau_perim): MAE 0.050
  max(D_uf, tau_width): MAE 0.038
  max(D_f, 2 tau_area): MAE 0.058
```

For all 4096 canonical cases:

```text
target D_0 level:
  max(D_f, D_f tau_nested): MAE 0.055
  max(D_uf, D_uf tau_perim): MAE 0.066
  max(D_uf, tau_width): MAE 0.075
```

The q-pooled tables were used for a separate check of moment scaling. For
`exponents_canonical_qpooled`, filtering to `H < 1`:

```text
xi_q - (qH - K(q)), all q: MAE 0.072
xi_1 - H: MAE 0.014
beta - (1 + xi_2): MAE 0.011
```

These are sanity checks only. The derivation targets box/Minkowski dimension,
whereas the empirical `D_sandbox_q2` is often numerically cleaner.

Gaussian contour-loop closure checks, after adding the Kondev-Henley-Salinas
external theorem:

```text
8192 fBm canonical:
  D_ind_filled_pw - (3-H)/2: MAE 0.052
  tau_nested - (4-2H)/(3-H): MAE 0.058
  tau_width - (2-H): MAE 0.044
  tau_area - (2-H)/2: MAE 0.022

4096 pooled fBm all thresholds:
  D_ind_filled_pw - (3-H)/2: MAE 0.062
  tau_nested - (4-2H)/(3-H): MAE 0.094
  tau_width - (2-H): MAE 0.092
  tau_area - (2-H)/2: MAE 0.064
```

## Perimeter-area algebra

Let

```text
p ~ ell^D_p
a ~ ell^D_m.
```

If one reports a perimeter-area "dimension" through

```text
p ~ a^(D_pa / 2),
```

then

```text
D_pa = 2 D_p / D_m.
```

Only when `D_m = 2` does this equal the boundary dimension `D_p`. This is why
filled area works and unfilled area mixes boundary and mass geometry.

## Statistical exponent algebra

For a 1D/shell spectrum `E(k) ~ k^(-beta)`,

```text
S_2(r) = 2 int (1 - cos(k r)) E(k) dk
       ~ r^(beta - 1)
```

when the inertial-range integral converges. Therefore

```text
beta = 1 + xi_2.
```

With FIF moment scaling

```text
xi_q = q H - K(q),
K(q) = C1 (q^alpha - q) / (alpha - 1),
```

we get

```text
beta = 1 + 2H - K(2)
H = (beta - 1 + K(2)) / 2.
```

This is an intermittency correction for estimating `H` from the spectrum, not
a derivation of a universal intermittency correction for threshold geometry.

## Additional notes and things not included as derivations

### Universal FIF correction to `D_e = 2 - H`

Temptation: replace `H` with `xi_q / q`, especially `xi_2 / 2`, producing
something like

```text
D_e ?= 2 - xi_2 / 2 = 2 - H + K(2)/2.
```

This has the wrong sign relative to the canonical FIF tables: increasing
intermittency often lowers the measured level-set dimensions at fixed `H`,
while this substitution raises them. More basically, threshold geometry
depends on threshold/exceedance fraction and connectivity, not only on field
increment moments.

### Individual contour dimension as a function of H (external closure)

Kondev-Henley-Salinas derive hyperscaling

```text
D_f (tau_KH - 1) = 2 - H
```

and, using the loop-correlation closure `x_l = 1/2`,

```text
D_f = (3 - H)/2
tau_KH - 1 = (4 - 2H)/(3 - H)
```

Their differential loop-length exponent uses `P(s) ~ s^-tau_KH`, while the
post uses `n(s) ~ s^(-1 - tau_s)`, so

```text
tau_nested = tau_KH - 1 = (4 - 2H)/(3 - H)
```

This belongs in the final as an external theorem/closure, not as something
derived from the component-size integral alone.

### Renyi-q generalization of the component-size theorem

The theorem above is a q=0 cover-count statement. It may have analogues for
q-weighted partition functions, but then the distribution of local occupancy
inside a component matters. I did not find a clean derivation that I trust.

## TODO / punted

- Decide whether the Gaussian contour-loop closure should be placed in the main
  post body or kept as an attributed sidebar, since it relies on an external
  loop-correlation closure rather than only on the definitions in the post.
- Work out whether a multifractal formalism for thresholded level sets can
  predict `D_q(threshold)` from `H, C1, alpha` plus threshold convention.
- Add a measured individual mass dimension `D_m` to the exponent tables, so
  the unfilled-area size-distribution relation can be checked directly as
  `D_m tau_area` rather than approximated by `2 tau_area`.
- Investigate whether the component-size theorem should be compared to
  `D_sandbox_q0`, `D_sandbox_q2`, or a separate box-counting estimate in the
  published text. The derivation itself is for box/Minkowski dimension.
- Check the high-H fBm spectral slope behavior near `H = 1`; the table has
  visible endpoint issues.
