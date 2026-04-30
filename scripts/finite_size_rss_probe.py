"""RSS probe for the finite-size convergence pipeline.

Runs the per-chunk pipeline (fBm gen → threshold → area size dist →
order-1 Haar → q=2 sandbox Rényi) on H=0.5 fBm at several
(grid_size, fields_per_chunk) combos and reports per-phase peak RSS
and wall-clock. Fits peak ≈ a + b·N² across grid sizes (1 field per
chunk) and peak ≈ a' + c·n_fields·N² at one mid size to separate
FFT/per-chunk overhead from per-field storage. Uses these to predict
the largest grid size that fits a given memory budget.

Backend: scaleinvariance torch + CPU + float32, matching the planned
production run.
"""

import argparse
import gc
import resource
import threading
import time

import numpy as np
import objscale
import scaleinvariance


# ---------------------------------------------------------------------------
# RSS measurement
# ---------------------------------------------------------------------------

def current_rss_gb():
    """Resident set size right now, GB. Reads /proc/self/status."""
    with open("/proc/self/status") as f:
        for line in f:
            if line.startswith("VmRSS:"):
                return int(line.split()[1]) / 1024 / 1024
    return float("nan")


def cumulative_peak_gb():
    """All-time peak RSS, GB. From getrusage."""
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024 / 1024


class RSSSampler:
    """Background thread that tracks max RSS over a window."""

    def __init__(self, interval_s=0.02):
        self.interval = interval_s
        self._stop = threading.Event()
        self._thread = None
        self.peak = 0.0
        self.start = 0.0

    def __enter__(self):
        self.start = current_rss_gb()
        self.peak = self.start
        self._stop.clear()
        self._thread = threading.Thread(target=self._run, daemon=True)
        self._thread.start()
        return self

    def _run(self):
        while not self._stop.is_set():
            cur = current_rss_gb()
            if cur > self.peak:
                self.peak = cur
            self._stop.wait(self.interval)

    def __exit__(self, *exc):
        self._stop.set()
        self._thread.join()
        # Catch any final tick.
        cur = current_rss_gb()
        if cur > self.peak:
            self.peak = cur


# ---------------------------------------------------------------------------
# Pipeline (one chunk)
# ---------------------------------------------------------------------------

def run_chunk(N, n_fields, area_bins, haar_lags):
    """Run the per-chunk pipeline once, return (timings, peak_per_phase)."""
    timings = {}
    peaks = {}

    # Phase 1: generate n_fields fBm fields, store stacked.
    with RSSSampler() as s:
        t0 = time.time()
        fields = np.empty((n_fields, N, N), dtype=np.float32)
        for i in range(n_fields):
            fields[i] = scaleinvariance.fBm_ND_circulant(
                (N, N), H=0.5, periodic=False,
            ).astype(np.float32, copy=False)
        timings["generate"] = time.time() - t0
    peaks["generate"] = s.peak

    # Phase 2: threshold to binary at the distributional mean (0 for fBm).
    with RSSSampler() as s:
        t0 = time.time()
        binaries = (fields > 0).astype(np.float32)
        timings["threshold"] = time.time() - t0
    peaks["threshold"] = s.peak

    # Phase 3: area size distribution over the chunk.
    with RSSSampler() as s:
        t0 = time.time()
        objscale.finite_array_size_distribution(
            list(binaries), "area", bins=area_bins, min_threshold=1,
        )
        timings["size_dist"] = time.time() - t0
    peaks["size_dist"] = s.peak

    # Phase 4: order-1 Haar averaged across fields (per-field loop).
    with RSSSampler() as s:
        t0 = time.time()
        haar_acc = np.zeros(len(haar_lags), dtype=np.float64)
        for i in range(n_fields):
            _, h = scaleinvariance.haar_fluctuation(
                fields[i], order=1, axis=0, max_sep=N // 2, lags=haar_lags,
            )
            haar_acc += np.asarray(h, dtype=np.float64)
        haar_acc /= n_fields
        timings["haar"] = time.time() - t0
    peaks["haar"] = s.peak

    # Phase 5: q=2 sandbox Rényi over the chunk.
    with RSSSampler() as s:
        t0 = time.time()
        objscale.ensemble_sandbox_renyi_dimension(
            list(binaries), q=2.0, minlength=2,
            interior_circles_only=False, nbins=50,
            point_reduction_factor=100, return_values=True,
        )
        timings["renyi"] = time.time() - t0
    peaks["renyi"] = s.peak

    del fields, binaries, haar_acc
    gc.collect()

    return timings, peaks


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def report_chunk(N, n_fields, timings, peaks):
    cum = cumulative_peak_gb()
    print(f"\n=== N={N}, n_fields={n_fields}  (chunk pixels: "
          f"{n_fields * N * N / 1e6:.1f} Mpix) ===")
    print(f"  {'phase':<10} {'time (s)':>10} {'peak RSS (GB)':>15}")
    for p in ("generate", "threshold", "size_dist", "haar", "renyi"):
        print(f"  {p:<10} {timings[p]:>10.2f} {peaks[p]:>15.2f}")
    print(f"  cumulative-peak RSS so far: {cum:.2f} GB")


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--budget-gb", type=float, default=62.0,
                        help="Memory budget for extrapolation, GB.")
    parser.add_argument("--sizes", type=int, nargs="+",
                        default=[512, 1024, 2048],
                        help="Grid sizes for the per-N (n=1) sweep.")
    parser.add_argument("--mid-size", type=int, default=1024,
                        help="Grid size used for the per-n_fields sweep.")
    parser.add_argument("--mid-n-fields", type=int, nargs="+",
                        default=[1, 4, 16],
                        help="n_fields values at --mid-size.")
    args = parser.parse_args()

    scaleinvariance.set_backend("torch")
    scaleinvariance.set_device("cpu")
    scaleinvariance.set_numerical_precision("float32")

    # ---- per-N sweep at n_fields=1 (worst-case ratio of overhead to storage)
    print("=" * 60)
    print("Per-N sweep, n_fields=1")
    print("=" * 60)
    per_N_peaks = []
    for N in args.sizes:
        haar_lags = np.unique(np.geomspace(2, N // 2, 50).astype(int))
        timings, peaks = run_chunk(N, 1, area_bins=50, haar_lags=haar_lags)
        report_chunk(N, 1, timings, peaks)
        per_N_peaks.append(max(peaks.values()))

    # ---- per-n_fields sweep at one mid size
    print("\n" + "=" * 60)
    print(f"Per-n_fields sweep at N={args.mid_size}")
    print("=" * 60)
    haar_lags_mid = np.unique(
        np.geomspace(2, args.mid_size // 2, 50).astype(int)
    )
    per_n_peaks = []
    for n in args.mid_n_fields:
        timings, peaks = run_chunk(
            args.mid_size, n, area_bins=50, haar_lags=haar_lags_mid,
        )
        report_chunk(args.mid_size, n, timings, peaks)
        per_n_peaks.append(max(peaks.values()))

    # ---- fit and extrapolate
    print("\n" + "=" * 60)
    print("Fits and extrapolation")
    print("=" * 60)

    Ns = np.asarray(args.sizes, dtype=float)
    per_N_peaks = np.asarray(per_N_peaks)
    X = np.column_stack([np.ones_like(Ns), Ns ** 2])
    a_N, b_N = np.linalg.lstsq(X, per_N_peaks, rcond=None)[0]
    print(f"\n  Per-N (n=1):   peak ≈ {a_N:.3f} + {b_N:.3e} × N²")
    print(f"    bytes/pix from slope b_N: {b_N * 1024 ** 3:.1f}")

    n_arr = np.asarray(args.mid_n_fields, dtype=float)
    per_n_peaks = np.asarray(per_n_peaks)
    Y = np.column_stack([np.ones_like(n_arr), n_arr * args.mid_size ** 2])
    a_n, c_n = np.linalg.lstsq(Y, per_n_peaks, rcond=None)[0]
    print(f"  Per-n_fields:  peak ≈ {a_n:.3f} + {c_n:.3e} × n × N² "
          f"(N={args.mid_size})")
    print(f"    bytes/pix per stored field from slope c_n: "
          f"{c_n * 1024 ** 3:.1f}")

    if b_N > 0:
        N_max_n1 = float(np.sqrt(max(0.0, (args.budget_gb - a_N) / b_N)))
        pow2 = 2 ** int(np.floor(np.log2(N_max_n1)))
        print(f"\n  Budget {args.budget_gb:.0f} GB, n_fields=1:  "
              f"N_max ≈ {N_max_n1:.0f}, largest power of 2 ≤ that: {pow2}")

    print("\nDone.")


if __name__ == "__main__":
    main()
