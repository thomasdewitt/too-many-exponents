"""Compare scale-range estimators against theoretical exponents.

For each .nc in analysis-results/4096/, fit measured exponents with five
scale-range estimators (central 90%, 75%, 50%, 25% of log-range plus a
central finite-difference), compare to known theoretical values, and
print per-family tables plus a final mean-absolute-error summary.
"""

import glob
import os
import warnings

import numpy as np
import xarray as xr
from rich.console import Console
from rich.panel import Panel
from rich.table import Table
from rich.text import Text

RESULTS_DIR = "analysis-results/4096"

FRACTIONS = [0.9, 0.75, 0.5, 0.25]
EST_LABELS = ["90%", "75%", "50%", "25%", "center"]

SF_HAAR_ORDERS = [0.5, 1.0, 1.5, 2.0, 2.5, 3.0]
RENYI_QS = np.round(np.arange(0, 5.25, 0.25), 2)
RENYI_QS_TABLE = [0.0, 1.0, 2.0, 3.0, 5.0]  # subset shown in per-case tables

console = Console(highlight=False)


# ---------------------------------------------------------------------------
# Theory (universal multifractal)
# ---------------------------------------------------------------------------

def K(q, C1, alpha):
    if C1 == 0:
        return 0.0
    return C1 / (alpha - 1) * (q ** alpha - q)


def theory_sf(q, H, C1, alpha):
    return q * H - K(q, C1, alpha)


theory_haar = theory_sf  # same form


def theory_spectrum(H, C1, alpha):
    # 1D spectrum of a scaling field: β = 1 + ξ_sf(2) = 1 + 2H - K(2).
    return 1 + 2 * H - K(2, C1, alpha)


def theory_renyi(H):
    # fBm: all Rényi dimensions equal 2 - H regardless of q or threshold.
    return 2 - H


# ---------------------------------------------------------------------------
# Slope fitting
# ---------------------------------------------------------------------------

def _slope_linreg(log_x, log_y, fraction):
    lo, hi = log_x.min(), log_x.max()
    c = 0.5 * (lo + hi)
    half = 0.5 * (hi - lo) * fraction
    mask = (log_x >= c - half) & (log_x <= c + half)
    if mask.sum() < 2:
        return np.nan
    slope, _ = np.polyfit(log_x[mask], log_y[mask], 1)
    return slope


def _slope_center(log_x, log_y):
    c = 0.5 * (log_x.min() + log_x.max())
    order = np.argsort(np.abs(log_x - c))
    i, j = sorted(order[:2])
    dx = log_x[j] - log_x[i]
    return (log_y[j] - log_y[i]) / dx if dx != 0 else np.nan


def estimate_slopes(log_x, log_y):
    return [_slope_linreg(log_x, log_y, f) for f in FRACTIONS] + [
        _slope_center(log_x, log_y)
    ]


# ---------------------------------------------------------------------------
# Curve loading + conversion to exponents
# ---------------------------------------------------------------------------

def _curve(ds, xname, yname, *, log_y=True):
    if xname not in ds.data_vars or yname not in ds.data_vars:
        return None
    x = np.asarray(ds[xname].values, dtype=float)
    y = np.asarray(ds[yname].values, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        lx = np.log10(x)
        ly = np.log10(y) if log_y else y
    mask = np.isfinite(lx) & np.isfinite(ly)
    if mask.sum() < 3:
        return None
    return lx[mask], ly[mask]


def measured_spectrum(ds):
    d = _curve(ds, "spectrum_x", "spectrum_y")
    if d is None:
        return None
    return [-s for s in estimate_slopes(*d)]


def measured_sf(ds, q):
    if q == 1:
        d = _curve(ds, "structure_func_x", "structure_func_y")
    else:
        qs = f"{q:g}"
        d = _curve(ds, f"structure_func_order_q{qs}_x",
                   f"structure_func_order_q{qs}_y")
    return estimate_slopes(*d) if d is not None else None


def measured_haar(ds, q):
    if q == 1:
        d = _curve(ds, "haar_x", "haar_y")
    else:
        qs = f"{q:g}"
        d = _curve(ds, f"haar_order_q{qs}_x", f"haar_order_q{qs}_y")
    return estimate_slopes(*d) if d is not None else None


def measured_sandbox(ds, q):
    qs = f"{q:g}"
    yname = f"sandbox_renyi_open_q{qs}_y"
    if yname not in ds.data_vars:
        return None
    if q == 1.0:
        # stored as <log10 M(r)>; slope vs log10(r) is D_1 directly
        d = _curve(ds, "sandbox_renyi_open_x", yname, log_y=False)
        return estimate_slopes(*d) if d is not None else None
    d = _curve(ds, "sandbox_renyi_open_x", yname)
    if d is None:
        return None
    return [s / (q - 1) for s in estimate_slopes(*d)]


def measured_box(ds, q):
    qs = f"{q:g}"
    yname = f"box_renyi_q{qs}_y"
    if yname not in ds.data_vars:
        return None
    if q == 1.0:
        # stored as Shannon entropy; slope vs log10(ε) is -D_1
        d = _curve(ds, "box_renyi_x", yname, log_y=False)
        if d is None:
            return None
        return [-s for s in estimate_slopes(*d)]
    d = _curve(ds, "box_renyi_x", yname)
    if d is None:
        return None
    return [s / (q - 1) for s in estimate_slopes(*d)]


# ---------------------------------------------------------------------------
# Case wrangling
# ---------------------------------------------------------------------------

def _g(x):
    """Short numeric format: 0.3 -> '0.3', 2.0 -> '2'."""
    return f"{x:g}"


def case_info(ds):
    a = ds.attrs
    H = float(a["H"])
    C1 = float(a["C1"])
    alpha = float(a["alpha"]) if "alpha" in a else None
    threshold = float(a["threshold"])
    thr_kind = str(a.get("threshold_kind", "canonical"))
    thr_param = a.get("threshold_param", None)
    if thr_param is not None:
        thr_param = float(thr_param) if not isinstance(thr_param, str) else thr_param
    return dict(H=H, C1=C1, alpha=alpha, threshold=threshold,
                threshold_kind=thr_kind, threshold_param=thr_param)


def case_label(ci):
    parts = [f"H={_g(ci['H'])}"]
    if ci["alpha"] is not None:
        parts.append(f"α={_g(ci['alpha'])}")
    parts.append(f"C1={_g(ci['C1'])}")
    if ci["threshold_kind"] == "percentile":
        parts.append(f"thr=p{int(ci['threshold_param'])} ({ci['threshold']:+.3f})")
    elif ci["threshold_kind"] == "moment":
        parts.append(f"thr=⟨f^{_g(ci['threshold_param'])}⟩ ({ci['threshold']:.3f})")
    else:
        parts.append(f"thr={_g(ci['threshold'])}")
    return "  ".join(parts)


def nc_files(results_dir):
    files = sorted(glob.glob(os.path.join(results_dir, "*.nc")))
    out = []
    for f in files:
        try:
            with xr.open_dataset(f) as ds:
                out.append((f, case_info(ds)))
        except Exception as e:
            console.print(f"[yellow]Skipping {f}: {e}[/]")
    return out


# ---------------------------------------------------------------------------
# Table rendering
# ---------------------------------------------------------------------------

def color_cells(theory, estimates):
    """Return a list of rich Text cells; best=green, worst=red."""
    errs = [abs(e - theory) if (e is not None and np.isfinite(e)) else np.inf
            for e in estimates]
    finite = [e for e in errs if np.isfinite(e)]
    cells = []
    if not finite:
        return [Text("—", style="dim") for _ in estimates]
    lo, hi = min(finite), max(finite)
    for e, err in zip(estimates, errs):
        if e is None or not np.isfinite(e):
            cells.append(Text("—", style="dim"))
        elif err == lo and lo < hi:
            cells.append(Text(f"{e:+.3f}", style="bold green"))
        elif err == hi and hi > lo:
            cells.append(Text(f"{e:+.3f}", style="red"))
        else:
            cells.append(Text(f"{e:+.3f}"))
    return cells


def make_table(title, case_col="Case"):
    t = Table(title=Text(title, style="bold cyan"),
              title_justify="left",
              show_header=True, header_style="bold",
              pad_edge=False, collapse_padding=True,
              border_style="grey50")
    t.add_column(case_col, style="bright_white")
    t.add_column("Metric", style="bright_white")
    t.add_column("Theory", style="bold yellow", justify="right")
    for lbl in EST_LABELS:
        t.add_column(lbl, justify="right")
    return t


def add_row(table, case, metric, theory, estimates, errors_accum, meta):
    if estimates is None:
        estimates = [None] * 5
    theory_text = Text(f"{theory:+.3f}", style="bold yellow")
    cells = color_cells(theory, estimates)
    table.add_row(case, metric, theory_text, *cells)
    # Accumulate errors for final summary.
    row = {"metric_group": meta["group"], "metric": metric, "case": case,
           "theory": theory, "q": meta.get("q"),
           "is_fbm": meta.get("is_fbm", False)}
    for lbl, e in zip(EST_LABELS, estimates):
        err = abs(e - theory) if (e is not None and np.isfinite(e)) else np.nan
        row[lbl] = err
    errors_accum.append(row)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    warnings.filterwarnings("ignore", message="Polyfit may be poorly conditioned")

    cases = nc_files(RESULTS_DIR)
    if not cases:
        console.print("[red]No .nc files found[/]")
        return

    fBm_cases = [(f, ci) for f, ci in cases if ci["C1"] == 0]
    fif_cases = [(f, ci) for f, ci in cases if ci["C1"] != 0]
    # Continuous-field metrics (β, SF, Haar) live only in the canonical .nc;
    # _mt_* threshold variants don't recompute them. Include both FIF and
    # canonical fBm — fBm just has K(q)=0, so the same theory formulas apply.
    continuous_cases = [(f, ci) for f, ci in cases
                        if ci["threshold_kind"] == "canonical"]

    errors_accum = []

    console.rule("[bold magenta]Estimator comparison — analysis-results/4096[/]",
                 style="magenta")
    console.print()
    console.print(Text("Legend: ", style="bold") +
                  Text("best per row (lowest |err|)", style="bold green") +
                  Text("   ") +
                  Text("worst per row", style="red") +
                  Text("   ") +
                  Text("— = not available", style="dim"))
    console.print()
    toc = Table.grid(padding=(0, 2))
    toc.add_column(style="dim")
    toc.add_column()
    toc.add_row("§1", "FIF + fBm  — Power spectrum β")
    toc.add_row("§2", "FIF + fBm  — Structure function ξ_sf(q)")
    toc.add_row("§3", "FIF + fBm  — Haar fluctuation ξ_h(q)")
    toc.add_row("§4", "fBm        — Rényi dimensions D_q (selected q, box + sandbox)")
    toc.add_row("§5", "Summary — mean |error| across all exponents")
    console.print(Panel(toc, title="Contents", border_style="dim"))
    console.print()

    # -----------------------------------------------------------------------
    # §1 — spectrum
    # -----------------------------------------------------------------------
    console.rule("[bold cyan]§1 — Power spectrum β  (FIF + fBm canonical)[/]",
                 style="cyan")
    t = make_table("β = 1 + 2H − K(2)   (K=0 for fBm)")
    for path, ci in continuous_cases:
        with xr.open_dataset(path) as ds:
            est = measured_spectrum(ds)
        th = theory_spectrum(ci["H"], ci["C1"], ci["alpha"])
        add_row(t, case_label(ci), "β", th, est, errors_accum,
                {"group": "spectrum", "q": None,
                 "is_fbm": ci["C1"] == 0})
    console.print(t)
    console.print()

    # -----------------------------------------------------------------------
    # §2 — structure function ξ_sf(q)
    # -----------------------------------------------------------------------
    console.rule("[bold cyan]§2 — Structure function ξ_sf(q)  (FIF + fBm canonical)[/]",
                 style="cyan")
    t = make_table("ξ_sf(q) = qH − K(q)   (K=0 for fBm)")
    prev_case = None
    for path, ci in continuous_cases:
        lbl = case_label(ci)
        with xr.open_dataset(path) as ds:
            for q in SF_HAAR_ORDERS:
                est = measured_sf(ds, q)
                th = theory_sf(q, ci["H"], ci["C1"], ci["alpha"])
                disp = lbl if lbl != prev_case else ""
                add_row(t, disp, f"ξ_sf(q={_g(q)})", th, est, errors_accum,
                        {"group": "structure_func", "q": float(q),
                         "is_fbm": ci["C1"] == 0})
                prev_case = lbl
        t.add_section()
    console.print(t)
    console.print()

    # -----------------------------------------------------------------------
    # §3 — Haar fluctuation ξ_h(q)
    # -----------------------------------------------------------------------
    console.rule("[bold cyan]§3 — Haar fluctuation ξ_h(q)  (FIF + fBm canonical)[/]",
                 style="cyan")
    t = make_table("ξ_h(q) = qH − K(q)   (K=0 for fBm)")
    prev_case = None
    for path, ci in continuous_cases:
        lbl = case_label(ci)
        with xr.open_dataset(path) as ds:
            for q in SF_HAAR_ORDERS:
                est = measured_haar(ds, q)
                th = theory_haar(q, ci["H"], ci["C1"], ci["alpha"])
                disp = lbl if lbl != prev_case else ""
                add_row(t, disp, f"ξ_h(q={_g(q)})", th, est, errors_accum,
                        {"group": "haar", "q": float(q),
                         "is_fbm": ci["C1"] == 0})
                prev_case = lbl
        t.add_section()
    console.print(t)
    console.print()

    # -----------------------------------------------------------------------
    # §4 — fBm Rényi (selected q shown; all q in final summary)
    # -----------------------------------------------------------------------
    console.rule(
        "[bold cyan]§4 — fBm: Rényi dimensions D_q (= 2−H for all q, thr)[/]",
        style="cyan",
    )
    t = make_table(f"Shown: q ∈ {RENYI_QS_TABLE} × (box, sandbox); all q "
                   f"(0..5 step 0.25) pooled in final summary")
    prev_case = None
    for path, ci in fBm_cases:
        lbl = case_label(ci)
        th = theory_renyi(ci["H"])
        with xr.open_dataset(path) as ds:
            for q in RENYI_QS:
                est_s = measured_sandbox(ds, q)
                est_b = measured_box(ds, q)
                in_table = q in RENYI_QS_TABLE
                if in_table:
                    disp = lbl if lbl != prev_case else ""
                    add_row(t, disp, f"D_q(sandbox, q={_g(q)})", th, est_s,
                            errors_accum,
                            {"group": "renyi_sandbox", "q": float(q),
                             "is_fbm": True})
                    add_row(t, "", f"D_q(box,    q={_g(q)})", th, est_b,
                            errors_accum,
                            {"group": "renyi_box", "q": float(q),
                             "is_fbm": True})
                    prev_case = lbl
                else:
                    # still accumulate for the summary
                    errors_accum.append({"metric_group": "renyi_sandbox",
                                         "metric": f"D_q(sandbox,q={_g(q)})",
                                         "case": lbl, "theory": th, "q": float(q),
                                         "is_fbm": True,
                                         **{lbl_: (abs(e - th) if (e is not None and np.isfinite(e)) else np.nan)
                                            for lbl_, e in zip(EST_LABELS, est_s or [None] * 5)}})
                    errors_accum.append({"metric_group": "renyi_box",
                                         "metric": f"D_q(box,q={_g(q)})",
                                         "case": lbl, "theory": th, "q": float(q),
                                         "is_fbm": True,
                                         **{lbl_: (abs(e - th) if (e is not None and np.isfinite(e)) else np.nan)
                                            for lbl_, e in zip(EST_LABELS, est_b or [None] * 5)}})
        t.add_section()
    console.print(t)
    console.print()

    # -----------------------------------------------------------------------
    # §5 — summary
    # -----------------------------------------------------------------------
    # Use only rows where all 5 estimators have finite errors. Missing data
    # produces NaN in all 5 estimators together (the entire variable is
    # absent), so this filter keeps the comparison apples-to-apples across
    # estimators without skewing toward whichever families happen to be
    # complete.
    contributing = [r for r in errors_accum
                    if all(np.isfinite(r[lbl]) for lbl in EST_LABELS)]
    by_group = {}
    for r in contributing:
        by_group.setdefault(r["metric_group"], []).append(r)

    console.rule("[bold magenta]§5 — Mean |error| across exponents[/]",
                 style="magenta")

    # Two headline numbers per estimator: pooled across all contributing rows,
    # and a "balanced" mean that weights each metric family equally so the
    # ranking isn't dominated by whichever family has the most rows.
    pooled = {lbl: float(np.mean([r[lbl] for r in contributing]))
              if contributing else float("nan") for lbl in EST_LABELS}
    family_means = {g: {lbl: float(np.mean([r[lbl] for r in rows]))
                        for lbl in EST_LABELS}
                    for g, rows in by_group.items()}
    balanced = {lbl: float(np.mean([fm[lbl] for fm in family_means.values()]))
                if family_means else float("nan") for lbl in EST_LABELS}

    n_total = len(contributing)
    n_requested = len(errors_accum)

    summary = Table(show_header=True, header_style="bold",
                    border_style="grey50")
    summary.add_column("Estimator", style="bold")
    summary.add_column(f"Pooled (N={n_total})", justify="right")
    summary.add_column(f"Balanced ({len(family_means)} families)",
                       justify="right")
    p_best, p_worst = min(pooled.values()), max(pooled.values())
    b_best, b_worst = min(balanced.values()), max(balanced.values())

    def _styled(v, lo, hi):
        if v == lo and lo < hi:
            return Text(f"{v:.4f}", style="bold green")
        if v == hi and hi > lo:
            return Text(f"{v:.4f}", style="red")
        return Text(f"{v:.4f}")

    for lbl in EST_LABELS:
        summary.add_row(lbl,
                        _styled(pooled[lbl], p_best, p_worst),
                        _styled(balanced[lbl], b_best, b_worst))
    console.print(Panel(summary,
                        title=Text("Final estimator ranking",
                                   style="bold magenta"),
                        subtitle=Text(
                            f"{n_requested - n_total} of {n_requested} "
                            f"requested rows excluded as missing data",
                            style="dim"),
                        border_style="magenta"))

    # Per-family breakdown — shows where each estimator wins/loses.
    console.print()
    console.rule("[dim]Per-family mean |error| (contributing rows only)[/]",
                 style="dim")
    g_tbl = Table(show_header=True, header_style="bold", border_style="grey50")
    g_tbl.add_column("Family", style="bright_white")
    for lbl in EST_LABELS:
        g_tbl.add_column(lbl, justify="right")
    g_tbl.add_column("N", justify="right", style="dim")
    for g in sorted(by_group):
        rows = by_group[g]
        vals = {lbl: float(np.mean([r[lbl] for r in rows])) for lbl in EST_LABELS}
        lo, hi = min(vals.values()), max(vals.values())
        cells = [g] + [_styled(vals[lbl], lo, hi) for lbl in EST_LABELS]
        cells.append(str(len(rows)))
        g_tbl.add_row(*cells)
    console.print(g_tbl)

    # Same breakdown, but restricted to orders 1 and 2 for SF/Haar/Rényi.
    # Spectrum is kept as-is since β has no q choice.
    target_qs = (1.0, 2.0)
    def _q12(r):
        if r["metric_group"] == "spectrum":
            return True
        q = r.get("q")
        if q is None:
            return False
        return any(abs(q - t) < 1e-6 for t in target_qs)

    q12 = [r for r in contributing if _q12(r)]
    by_group_q12 = {}
    for r in q12:
        by_group_q12.setdefault(r["metric_group"], []).append(r)

    console.print()
    console.rule("[dim]Per-family mean |error| — orders 1 & 2 only "
                 "(β kept; SF/Haar/Rényi restricted to q ∈ {1, 2})[/]",
                 style="dim")
    g_tbl2 = Table(show_header=True, header_style="bold", border_style="grey50")
    g_tbl2.add_column("Family", style="bright_white")
    for lbl in EST_LABELS:
        g_tbl2.add_column(lbl, justify="right")
    g_tbl2.add_column("N", justify="right", style="dim")
    for g in sorted(by_group_q12):
        rows = by_group_q12[g]
        vals = {lbl: float(np.mean([r[lbl] for r in rows])) for lbl in EST_LABELS}
        lo, hi = min(vals.values()), max(vals.values())
        cells = [g] + [_styled(vals[lbl], lo, hi) for lbl in EST_LABELS]
        cells.append(str(len(rows)))
        g_tbl2.add_row(*cells)
    console.print(g_tbl2)

    # Same breakdown, but restricted to fBm (C1 = 0) cases only.
    fbm_rows = [r for r in contributing if r.get("is_fbm")]
    by_group_fbm = {}
    for r in fbm_rows:
        by_group_fbm.setdefault(r["metric_group"], []).append(r)

    console.print()
    console.rule("[dim]Per-family mean |error| — fBm only (C1 = 0)[/]",
                 style="dim")
    g_tbl3 = Table(show_header=True, header_style="bold", border_style="grey50")
    g_tbl3.add_column("Family", style="bright_white")
    for lbl in EST_LABELS:
        g_tbl3.add_column(lbl, justify="right")
    g_tbl3.add_column("N", justify="right", style="dim")
    for g in sorted(by_group_fbm):
        rows = by_group_fbm[g]
        vals = {lbl: float(np.mean([r[lbl] for r in rows])) for lbl in EST_LABELS}
        lo, hi = min(vals.values()), max(vals.values())
        cells = [g] + [_styled(vals[lbl], lo, hi) for lbl in EST_LABELS]
        cells.append(str(len(rows)))
        g_tbl3.add_row(*cells)
    console.print(g_tbl3)


if __name__ == "__main__":
    main()
