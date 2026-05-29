"""verify.py — numerical sanity checks for every derived identity in
index.html. Run after regenerating the empirical_relationships tables to
confirm the relations still hold.

Each section corresponds to one boxed equation or numerical check in the
HTML. Output prints the predicted and observed values side by side, plus
a one-line summary of typical error.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
from load_tables import load_table


def section(t: str) -> None:
    print("\n" + "=" * 72)
    print(t)
    print("=" * 72)


canon = load_table("exponents_canonical")
# The 8192 fBm set was restructured (commit cc30217 / d76dd80) into a
# threshold-pooled table with 7 H-values x 5 thresholds. The mean-threshold
# rows (threshold_tag == "canonical") are the direct successor of the old
# exponents_fbm_8192_canonical table this script originally loaded.
fbm8 = load_table("exponents_fbm_8192_pooled")
fbm8 = fbm8[fbm8["threshold_tag"] == "canonical"].reset_index(drop=True)
pooled = load_table("exponents_pooled")


# ---------------------------------------------------------------------------
section("1.  τ_w = D_i^f · τ_n   (change of variable, nested perimeter)")
df = canon.copy()
df["lhs"] = df["size_dist_width"]
df["rhs"] = df["D_ind_filled_pw"] * df["size_dist_nested_perim"]
df["ratio"] = df["lhs"] / df["rhs"]
print(df[["case", "H", "C1", "lhs", "rhs", "ratio"]].head(10).to_string(index=False))
print(f"  mean |ratio - 1| (all 27 cases) = "
      f"{(df['ratio']-1).abs().mean():.4f}")


# ---------------------------------------------------------------------------
section("2.  τ_w = 2 τ_a   (filled clouds)")
df = canon.copy()
df["lhs"] = df["size_dist_width"]
df["rhs"] = 2 * df["size_dist_area"]
df["diff"] = df["lhs"] - df["rhs"]
print(df[["case", "H", "C1", "lhs", "rhs", "diff"]].head(10).to_string(index=False))
print(f"  mean |diff| (all 27) = {df['diff'].abs().mean():.4f}  "
      f"(systematic: τ_w < 2τ_a from shape-factor finite-size bias)")


# ---------------------------------------------------------------------------
section("3.  τ_w = D_i^uf · τ_p   (summed perimeter)")
df = canon.copy()
df["lhs"] = df["size_dist_width"]
df["rhs"] = df["D_ind_unfilled_pw"] * df["size_dist_perim"]
df["ratio"] = df["lhs"] / df["rhs"]
print(df[["case", "H", "C1", "lhs", "rhs", "ratio"]].head(10).to_string(index=False))
print(f"  mean |ratio - 1| = {(df['ratio']-1).abs().mean():.4f}")


# ---------------------------------------------------------------------------
section("4.  τ_p / τ_n = D_i^f / D_i^uf   (corollary)")
df = canon.copy()
df["lhs"] = df["size_dist_perim"] / df["size_dist_nested_perim"]
df["rhs"] = df["D_ind_filled_pw"] / df["D_ind_unfilled_pw"]
df["diff"] = df["lhs"] - df["rhs"]
print(df[["case", "H", "C1", "lhs", "rhs", "diff"]].head(10).to_string(index=False))
print(f"  mean |diff| = {df['diff'].abs().mean():.4f}")


# ---------------------------------------------------------------------------
section("5.  D_e ≈ max(D_i^f, τ_w)  (ensemble dim from box-counting)")
df = canon.copy()
df["D_e_obs"] = df["D_sandbox_q0"]
df["pred"] = np.maximum(df["D_ind_filled_pw"], df["size_dist_width"])
df["diff"] = df["D_e_obs"] - df["pred"]
print(df[["case", "H", "C1", "D_e_obs", "pred", "diff"]].head(10).to_string(index=False))
fbm_only = df[df["C1"] == 0]
print(f"  fBm cases:  mean |diff| = {fbm_only['diff'].abs().mean():.4f}")
print(f"  FIF cases:  mean |diff| = "
      f"{df[df['C1']>0]['diff'].abs().mean():.4f}  "
      f"(formula degrades to upper bound under intermittency)")


# ---------------------------------------------------------------------------
section("6.  D_cloudy = 2 · D_i^{uf,pw} / D_i^{uf,pa}  (cluster cloudy dim)")
df = canon.copy()
df["D_cloudy"] = 2 * df["D_ind_unfilled_pw"] / df["D_ind_unfilled_pa"]
print(df[["case", "H", "C1", "D_ind_unfilled_pa", "D_ind_unfilled_pw",
          "D_cloudy"]].head(10).to_string(index=False))
print(f"  mean D_cloudy across all 27 cases = {df['D_cloudy'].mean():.3f}")
print(f"  std                              = {df['D_cloudy'].std():.3f}  "
      f"(theoretical value at mean threshold is 2)")


# ---------------------------------------------------------------------------
section("7.  D_e = 2 - H for fBm  (post appendix)")
for df, label in [(canon[canon["C1"] == 0], "canonical fBm"),
                  (fbm8[fbm8["C1"] == 0], "fBm 8192")]:
    df = df.copy()
    df["pred"] = 2 - df["H"]
    df["diff"] = df["D_sandbox_q0"] - df["pred"]
    print(f"\n  {label}:")
    print(df[["case", "H", "pred", "D_sandbox_q0", "diff"]].to_string(index=False))


# ---------------------------------------------------------------------------
section("8.  ξ_h(q) = qH - K(q)  (FIF construction)")
def K_LS(q, C1, alpha):
    if C1 == 0: return 0.0
    if abs(alpha - 1) < 1e-3: return C1 * q * np.log(q)
    return (C1 / (alpha - 1)) * (q**alpha - q)

rows = []
for _, r in canon.iterrows():
    for q in [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]:
        theo = q * r["H"] - K_LS(q, r["C1"], r["alpha"])
        emp = r[f"xi_h_q{q:g}"]
        rows.append({"q": q, "diff": (emp - theo) if pd.notna(emp) else np.nan})
df_xi = pd.DataFrame(rows).dropna()
print(f"  mean |diff| across all (case, q) pairs = {df_xi['diff'].abs().mean():.4f}")
print(f"  mean |diff| restricted to q ≤ 2        = "
      f"{df_xi[df_xi['q'] <= 2]['diff'].abs().mean():.4f}")


# ---------------------------------------------------------------------------
section("9.  β = 1 + ξ_h(2) = 1 + 2H - K(2)  (isotropic 2D spectrum)")
df = canon.copy()
df["pred"] = 1 + df["xi_h_q2"]
df["diff"] = df["beta"] - df["pred"]
print(df[["case", "H", "C1", "beta", "pred", "diff"]].head(10).to_string(index=False))
print(f"  mean |diff| (all) = {df['diff'].abs().mean():.4f}")
print(f"  mean |diff| (excluding H=1) = "
      f"{df[df['H'] != 1]['diff'].abs().mean():.4f}  "
      f"(H=1 has known spectral-domain bias)")


# ---------------------------------------------------------------------------
section("10.  2 D_e + β = 5  (cross-link, fBm only)")
for df, label in [(canon[canon["C1"] == 0], "canonical fBm"),
                  (fbm8[(fbm8["C1"] == 0) & fbm8["beta"].notna()], "fBm 8192")]:
    df = df.copy()
    df["LHS"] = 2 * df["D_sandbox_q0"] + df["beta"]
    df["diff_5"] = df["LHS"] - 5
    print(f"\n  {label}:")
    print(df[["case", "H", "D_sandbox_q0", "beta", "LHS",
              "diff_5"]].to_string(index=False))
