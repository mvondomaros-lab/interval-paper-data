# interval-paper-data: copy of the SC/6-MHO bulk-window analysis script bw_run3.py, as run for the pooled
# 0-204 ns result (first 2 ns of each replica discarded). Everything below this header is unchanged.
# Paths in the code refer to the original working folders; see bulk-window/README.md.
# [SC/6-MHO: 3-way merge of bulk-window-6mho/analysis2/bw_run2.py with the changes water analysis2 -> analysis3 (extension, 2026-12-27; water/acetone text kept as provenance), 6-MHO constants and paths.]
"""(Copy of analysis2/bw_run2.py for the EXTENDED second run, 2026-12-27: packed3 (seg001-006, 0-204 ns),
results3/p3, re-made old-window .npy copies; new modes combined_ext / newall_ext for the extension alone,
102-204 ns = frames 51,000,000..end. PDDA settings unchanged.)

PDDA runs for the SECOND SC/acetone bulk-window run (copy of bulk-window-6mho/analysis/bw_run.py;
wraps the rta_combined.py of this folder (water), settings unchanged).
PDDA runs for the SECOND SC/6-MHO bulk-window run (copy of bulk-window-acetone/analysis2/bw_run2.py, from bulk-window-6mho/analysis/bw_run.py;
wraps the 6-MHO rta_combined.py, settings unchanged).

The new replicas come as compact, estimator-exact files (../packed2/rNN.npz, see
../cluster/encode2.py). They are decoded lazily: PDDA receives an object whose __array__
returns x' (float64, first 2 ns dropped as in rta_combined.load_new) or x' - BOX, so the 16
replicas never sit in memory at once. Values equal those rta_combined.py would pass.

Modes (all on rta_combined's grids, widths, sampling period, symmetry, blocking SEMs):
  oldext            old windows only, extended grid     -> ../results2/p2/oldext   (+ cache, summary)
  oldwin <k>        old window k alone, extended grid   -> ../results2/p2/old<k>.npz
  rep <rNN>         one replica (sources B and A)       -> ../results2/p2/reps/<rNN>.npz
  newall            all 16 replicas, no old windows     -> ../results2/p2/newall   (+ cache, summary)
  combined          old windows + 16 replicas           -> ../results2/p2/combined (+ cache, summary)
  newonly           x' frame, reflection about L_z/2    -> ../results2/p2/newonly.npz
Each .npz holds D, blocking SEM, n_time_origins and the integer sums N (observed time origins)
and S (sum of exit steps) per (L, c), from which pooled D = L^2 / (12 dt S / N) exactly.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rta_combined as rc  # noqa: E402
from pdda import analyze_diffusivity  # noqa: E402
from pdda.rta import RTAWindow, WallDomain  # noqa: E402

BW = HERE.parent
PACKED = BW / "packed3"
OUT = BW / "results3" / "p3"
NPY_OLD = Path("old_windows_npy")  # local folder with the original windows as .npy
REPS = [f"r{k:02d}" for k in range(1, 17)]
DISCARD = int(round(2.0 * 1000.0 / rc.SAMPLING_PERIOD))
EXT_START = 51_000_000   # frame of step 51e6 = 102 ns (end of seg003, start of the extension)


def decode(rep):
    z = np.load(PACKED / f"{rep}.npz")   # cluster/shrink2.py format: q = q0 + cumsum(int8 dq), exact
    q = (int(z["q0"]) + np.concatenate(([0], np.cumsum(z["dq"], dtype=np.int64)))).astype(np.uint16)
    x = float(z["x0"]) + q.astype(np.float64) / float(z["scale"])
    x[z["idx"]] = z["patch"]
    return x


class Lazy:
    """x' of one replica (after the 2 ns discard), minus `shift`, built on demand."""

    def __init__(self, rep, shift=None, start=DISCARD):
        self.rep, self.shift, self.start = rep, shift, start

    def __array__(self, dtype=None, copy=None):
        x = decode(self.rep)[self.start:]
        if self.shift is not None:
            x = x - self.shift
        return x if dtype is None else x.astype(dtype, copy=False)


def check_rep(rep):
    x = decode(rep)[DISCARD:]
    jump = float(np.abs(np.diff(x)).max())
    assert jump <= 1.0 and x.min() >= rc.LOWER - 1.0 and x.max() <= rc.UPPER + 1.0, (rep, x.min(), x.max(), jump)
    return {"frames": int(x.size), "x_min": float(x.min()), "x_max": float(x.max()), "max_step": jump}


def new_windows(reps, start=DISCARD):
    wins = []
    for k, r in enumerate(reps):
        wins.append(RTAWindow([Lazy(r, None, start)], WallDomain(rc.LOWER, rc.UPPER), label=f"new{k}B"))
        wins.append(RTAWindow([Lazy(r, rc.BOX, start)], WallDomain(rc.LOWER - rc.BOX, rc.UPPER - rc.BOX), label=f"new{k}A"))
    return wins


def sums(an):
    h = an.histograms
    shape = an.diffusivities.shape
    N = np.zeros(shape, np.int64); S = np.zeros(shape, np.int64)
    n = h.observed_duration_steps.astype(np.int64); c = h.observed_counts.astype(np.int64)
    np.add.at(N, (h.observed_width_indices, h.observed_center_indices), c * n)
    np.add.at(S, (h.observed_width_indices, h.observed_center_indices), c * (n * (n + 1) // 2))
    return N, S


def d_from_sums(N, S, widths, dt=rc.SAMPLING_PERIOD):
    D = np.full(N.shape, np.nan)
    ok = N > 0
    res = np.where(ok, dt * S / np.where(ok, N, 1), np.nan)
    good = ok & (res > 0)
    D[good] = (np.broadcast_to(widths[:, None], N.shape)[good] ** 2) / (12.0 * res[good])
    return D


def save(an, path, extra=None):
    N, S = sums(an)
    Dr = d_from_sums(N, S, an.interval_widths)
    same = bool(np.array_equal(np.isnan(Dr), np.isnan(an.diffusivities)) and
                np.array_equal(Dr[np.isfinite(Dr)], an.diffusivities[np.isfinite(Dr)]))
    path.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(path, positions=an.positions, widths=an.interval_widths, D=an.diffusivities,
                        sem=an.diffusivity_sems, n=an.n_time_origins, N=N, S=S, nll=an.excess_nll,
                        cens=an.terminal_censored_fractions)
    return same


def analyze(wins, positions=rc.GRID_NEW, center=0.0):
    return analyze_diffusivity(wins, positions=positions, interval_widths=rc.WIDTHS,
                               sampling_period=rc.SAMPLING_PERIOD, symmetry_center=center, uncertainty="blocking")


def main():
    mode = sys.argv[1]
    t0 = time.time()
    info = {"mode": mode}
    if mode == "oldext":
        an = analyze(rc.old_windows(NPY_OLD))
        rc.summarize(an, OUT / "oldext", "old windows, extended grid (second-run analysis)")
        info["sums_reproduce_D"] = save(an, OUT / "oldext.npz")
    elif mode == "oldwin":
        k = int(sys.argv[2])
        an = analyze([RTAWindow([rc.load_old(k, NPY_OLD)], WallDomain(*rc.OLD_BOUNDS[k]), label=f"old{k}")])
        info["sums_reproduce_D"] = save(an, OUT / f"old{k}.npz")
    elif mode == "rep":
        rep = sys.argv[2]
        info["check"] = check_rep(rep)
        an = analyze(new_windows([rep]))
        info["sums_reproduce_D"] = save(an, OUT / "reps" / f"{rep}.npz")
    elif mode == "newall":
        an = analyze(new_windows(REPS))
        rc.summarize(an, OUT / "newall", "new window alone (16 replicas, discard 2 ns)")
        info["sums_reproduce_D"] = save(an, OUT / "newall.npz")
    elif mode == "combined":
        an = analyze(rc.old_windows(NPY_OLD) + new_windows(REPS))
        rc.summarize(an, OUT / "combined", "old + new (16 replicas, discard 2 ns)")
        info["sums_reproduce_D"] = save(an, OUT / "combined.npz")
    elif mode == "combined_ext":
        an = analyze(rc.old_windows(NPY_OLD) + new_windows(REPS, EXT_START))
        rc.summarize(an, OUT / "combined_ext", "old + new extension alone (16 replicas, 102-204 ns)")
        info["sums_reproduce_D"] = save(an, OUT / "combined_ext.npz")
    elif mode == "newall_ext":
        an = analyze(new_windows(REPS, EXT_START))
        rc.summarize(an, OUT / "newall_ext", "new window alone, extension alone (16 replicas, 102-204 ns)")
        info["sums_reproduce_D"] = save(an, OUT / "newall_ext.npz")
    elif mode == "newonly":
        abs_c = np.arange(32.5, 47.5 + 0.25, 0.5)
        an = analyze([RTAWindow([Lazy(r)], WallDomain(rc.LOWER, rc.UPPER)) for r in REPS], positions=abs_c, center=rc.BOX / 2)
        info["sums_reproduce_D"] = save(an, OUT / "newonly.npz")
    info["seconds"] = round(time.time() - t0, 1)
    print(json.dumps(info), flush=True)
    log = OUT / "runs.jsonl"
    log.parent.mkdir(parents=True, exist_ok=True)
    with open(log, "a") as f:
        f.write(json.dumps(info) + "\n")


if __name__ == "__main__":
    main()
