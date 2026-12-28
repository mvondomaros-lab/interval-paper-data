# interval-paper-data: copy of the SC/6-MHO bulk-window analysis script rta_combined.py, as run for the pooled
# 0-204 ns result (first 2 ns of each replica discarded). Everything below this header is unchanged.
# Paths in the code refer to the original working folders; see bulk-window/README.md.
"""RTA for SC/6-MHO (second-run analysis; copy of bulk-window-acetone/analysis2/rta_combined.py with 6-MHO paths): the seven published ABF windows plus the new bulk window across the boundary.

Criteria are fixed before production and equal the published notebook
(~/Projects/PDDA/notebooks/sc_6mho.ipynb): sampling period 0.002 ps, widths 0.5-15 A in 0.5 A
steps, 0.5 A position grid, reflection symmetry about 0, blocking SEMs,
select_profile(plateau_tolerance=0.05) with its defaults (minimum_plateau_points=2, origin=0).
The only change is the grid: it extends to |c| = 47.5 A (the boundary is at L_z/2 = 47.5719 A).

New window. Colvars writes x' = wrap_[0, L_z)(min-image dz), continuous through L_z/2, walls at
[32, L_z - 32]. Each replica (one continuous trajectory) enters PDDA twice, as two sources:
  B: x'          domain (32, L_z - 32)        -> intervals centred on the + side, |c| <= 47.5
  A: x' - L_z    domain (32 - L_z, -32)       -> intervals centred on the - side, |c| <= 47.5
In both, x is the old-frame coordinate where it lies in (-L_z/2, L_z/2] and continues
smoothly beyond, so an interval that reaches past the boundary sees the molecule's motion
there instead of a jump. Positions are restricted to |c| <= 47.5, so no interval is centred
beyond the boundary, and A and B use the data of the - and + side respectively.
PDDA's reflection about 0 then pools the two sides, as for the old windows.

Modes
  validate                 old windows only, the cached grid; compare with the PDDA cache
  oldext                   old windows only on the extended grid (control for the grid change)
  combined <x' files...>   old + new; x' files are .npy/.npz/.z of one replica each
  newonly  <x' files...>   new window alone, in the x' frame with reflection about L_z/2
                           (single source per replica, proper blocking SEMs) -- flatness check
  maptest  <x' files...>   new window alone through the A/B mapping; must reproduce newonly's
                           D and NLL exactly at matching |c| (unit test of the mapping)
  replicase <x' files...> standard errors from the scatter between replicas:
                           each replica analysed alone (x' frame, reflection about L_z/2), then
                           SE(c, L) = SD_r(D_r) / sqrt(K) and the jackknife-free ratio to the pooled
                           blocking SEM; written to replica_se.npz / replica_se.tsv. Used for the
                           reported errors; select_profile does not use SEMs.
Positions: the grid is the old 0.5 A grid in the old frame, |c| <= 47.5. Source B (x') gives the
+ side and source A (x' - L_z) the - side, so both sides lie exactly on the grid and no position
is centred beyond L_z/2 = 47.57 A (the 0.14 A offset of x' grid points beyond L_z/2 never arises).
Options: --discard-ns T  (drop the first T ns of every replica; default 2)
         --npy-dir DIR   (cache old windows as .npy there for fast reloads)
         --out DIR       (default ../results/<mode>)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

PDDA = Path.home() / "Projects/PDDA"
sys.path.insert(0, str(PDDA / "notebooks"))
from cache_helpers import read_diffusivity_analysis_cache, write_diffusivity_analysis_cache  # noqa: E402
from pdda import analyze_diffusivity  # noqa: E402
from pdda.rta import RTAWindow, WallDomain  # noqa: E402

HERE = Path(__file__).resolve().parent
RAW = PDDA / "data/raw/sc_6mho"
CACHE = PDDA / "data/cache/sc_6mho"
SAMPLING_PERIOD = 0.002
WIDTHS = np.arange(0.5, 15.0 + 0.5, 0.5)
TOLERANCE = 0.05
OLD_BOUNDS = {1: (-45.0, -30.0), 2: (-35.0, -20.0), 3: (-25.0, -5.0), 4: (-10.0, 10.0),
              5: (5.0, 25.0), 6: (20.0, 35.0), 7: (30.0, 45.0)}
BOX = 95.143797
LOWER, UPPER = 32.0, BOX - 32.0
GRID_OLD = np.arange(-44.5, 44.5 + 0.25, 0.5)        # = regular_positions((-45, 45), 0.5)
GRID_NEW = np.arange(-47.5, 47.5 + 0.25, 0.5)


def load_old(index, npy_dir):
    path = RAW / f"window_{index:02d}.z"
    if npy_dir is not None:
        npy = Path(npy_dir) / f"window_{index:02d}.npy"
        if npy.exists():
            return np.load(npy, mmap_mode="r")
        x = np.loadtxt(path)
        np.save(npy, x)
        return np.load(npy, mmap_mode="r")
    return path


def load_new(path, discard_ns):
    p = Path(path)
    if p.suffix == ".npy":
        x = np.load(p)
    elif p.suffix == ".npz":
        x = np.load(p)["x"]
    else:
        x = np.loadtxt(p)
    x = np.asarray(x, dtype=np.float64)
    x = x[int(round(discard_ns * 1000.0 / SAMPLING_PERIOD)):]
    jump = np.abs(np.diff(x)).max()
    if jump > 1.0 or x.min() < LOWER - 1.0 or x.max() > UPPER + 1.0:
        raise ValueError(f"{p}: x' outside the window or jumps ({x.min():.3f}, {x.max():.3f}, max step {jump:.3f})")
    return x


def old_windows(npy_dir):
    return [RTAWindow([load_old(i, npy_dir)], WallDomain(*b), label=f"old{i}") for i, b in OLD_BOUNDS.items()]


def new_windows_mapped(trajs):
    wins = []
    for k, x in enumerate(trajs):
        wins.append(RTAWindow([x], WallDomain(LOWER, UPPER), label=f"new{k}B"))
        wins.append(RTAWindow([x - BOX], WallDomain(LOWER - BOX, UPPER - BOX), label=f"new{k}A"))
    return wins


def summarize(analysis, out, label):
    sel = analysis.select_profile(plateau_tolerance=TOLERANCE)
    out.mkdir(parents=True, exist_ok=True)
    write_diffusivity_analysis_cache(out / "cache", analysis, metadata={"label": label})
    rows = ["L\tbulk_D\tplateau_start\tplateau_points\trel_trend\trel_scatter\tcompatible\t"
            "outer_D\touter_SEM\touter_c"]
    for i, L in enumerate(analysis.interval_widths):
        d = analysis.diffusivities[i]; s = analysis.diffusivity_sems[i] if analysis.diffusivity_sems is not None else d * np.nan
        ok = np.isfinite(d) & (analysis.positions >= 0)
        j = np.flatnonzero(ok)[-1] if ok.any() else None
        rows.append("\t".join(map(str, [L, round(sel.bulk_diffusivities[i], 5), sel.spatial_plateau_starts[i],
                    sel.spatial_plateau_point_counts[i], round(sel.spatial_plateau_relative_trends[i], 4),
                    round(sel.spatial_plateau_relative_scatters[i], 4), bool(sel.plateau_compatible[i]),
                    None if j is None else round(d[j], 5), None if j is None else round(s[j], 5),
                    None if j is None else analysis.positions[j]])))
    (out / "bulk_vs_width.tsv").write_text("\n".join(rows) + "\n")
    (out / "selection.txt").write_text(sel.summary() + "\n" + "\n".join(m.summary() for m in analysis.constant_width_minima()) + "\n")
    print(sel.summary())
    return sel


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["validate", "oldext", "combined", "newonly", "maptest", "replicase"])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--discard-ns", type=float, default=2.0)
    ap.add_argument("--npy-dir", default=None)
    ap.add_argument("--out", default=None)
    a = ap.parse_args()
    out = Path(a.out) if a.out else HERE.parent / "results" / a.mode

    if a.mode == "validate":
        an = analyze_diffusivity(old_windows(a.npy_dir), positions=GRID_OLD, interval_widths=WIDTHS,
                                 sampling_period=SAMPLING_PERIOD, symmetry_center=0.0, uncertainty="blocking")
        sel = summarize(an, out, "old windows, cached grid")
        ref = read_diffusivity_analysis_cache(CACHE).analysis
        ref_sel = ref.select_profile(plateau_tolerance=TOLERANCE)
        cmp = {}
        for name in ("diffusivities", "diffusivity_sems", "excess_nll"):
            x, y = getattr(an, name), getattr(ref, name)
            same_nan = bool(np.array_equal(np.isnan(x), np.isnan(y)))
            m = np.isfinite(x) & np.isfinite(y)
            cmp[name] = {"same_nan_pattern": same_nan, "max_abs_diff": float(np.abs(x[m] - y[m]).max()),
                         "max_rel_diff": float(np.abs(x[m] / y[m] - 1).max())}
        cmp["n_time_origins_equal"] = bool(np.array_equal(an.n_time_origins, ref.n_time_origins))
        cmp["positions_equal"] = bool(np.array_equal(an.positions, ref.positions))
        cmp["selection"] = sel.summary()
        cmp["selection_cache"] = ref_sel.summary()
        cmp["bulk_D_max_abs_diff"] = float(np.nanmax(np.abs(sel.bulk_diffusivities - ref_sel.bulk_diffusivities)))
        cmp["compatible_equal"] = bool(np.array_equal(sel.plateau_compatible, ref_sel.plateau_compatible))
        (out / "validation.json").write_text(json.dumps(cmp, indent=1) + "\n")
        print(json.dumps(cmp, indent=1))
        return

    if a.mode == "oldext":  # control: old windows only on the extended grid (grid effect alone)
        an = analyze_diffusivity(old_windows(a.npy_dir), positions=GRID_NEW, interval_widths=WIDTHS,
                                 sampling_period=SAMPLING_PERIOD, symmetry_center=0.0, uncertainty="blocking")
        summarize(an, out, "old windows, extended grid")
        return
    trajs = [load_new(f, a.discard_ns) for f in a.files]
    if a.mode == "combined":
        wins = old_windows(a.npy_dir) + new_windows_mapped(trajs)
        an = analyze_diffusivity(wins, positions=GRID_NEW, interval_widths=WIDTHS,
                                 sampling_period=SAMPLING_PERIOD, symmetry_center=0.0, uncertainty="blocking")
        summarize(an, out, f"old + new ({len(trajs)} replicas, discard {a.discard_ns} ns)")
    elif a.mode == "replicase":
        abs_c = np.arange(32.5, 47.5 + 0.25, 0.5)
        per = []
        for x in trajs:
            r = analyze_diffusivity([RTAWindow([x], WallDomain(LOWER, UPPER))], positions=abs_c,
                                    interval_widths=WIDTHS, sampling_period=SAMPLING_PERIOD,
                                    symmetry_center=BOX / 2, uncertainty="blocking")
            per.append((r.diffusivities, r.diffusivity_sems))
        Dr = np.array([q[0] for q in per]); Sr = np.array([q[1] for q in per]); K = Dr.shape[0]
        se = np.nanstd(Dr, axis=0, ddof=1) / np.sqrt(K)
        pooled_blk = np.sqrt(np.nansum(Sr ** 2, axis=0)) / K
        out.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out / "replica_se.npz", abs_c=abs_c, widths=WIDTHS, D_rep=Dr, sem_rep=Sr,
                            se_between=se, se_blocking_mean=pooled_blk)
        rows = ["L\tc\tmean_D\tSE_between_replicas\tSE_blocking\tratio"]
        for i, L in enumerate(WIDTHS):
            for j, c in enumerate(abs_c):
                if np.isfinite(se[i, j]):
                    rows.append(f"{L}\t{c}\t{np.nanmean(Dr[:, i, j]):.5f}\t{se[i, j]:.5f}\t{pooled_blk[i, j]:.5f}\t{se[i, j] / pooled_blk[i, j]:.3f}")
        (out / "replica_se.tsv").write_text("\n".join(rows) + "\n")
    elif a.mode == "maptest" or a.mode == "newonly":
        abs_c = np.arange(32.5, 47.5 + 0.25, 0.5)
        ref = analyze_diffusivity([RTAWindow([x], WallDomain(LOWER, UPPER)) for x in trajs], positions=abs_c,
                                  interval_widths=WIDTHS, sampling_period=SAMPLING_PERIOD,
                                  symmetry_center=BOX / 2, uncertainty="blocking")
        out.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(out / "newonly.npz", abs_c=abs_c, widths=WIDTHS, D=ref.diffusivities,
                            sem=ref.diffusivity_sems, nll=ref.excess_nll, n=ref.n_time_origins)
        if a.mode == "maptest":
            an = analyze_diffusivity(new_windows_mapped(trajs), positions=GRID_NEW, interval_widths=WIDTHS,
                                     sampling_period=SAMPLING_PERIOD, symmetry_center=0.0, uncertainty="blocking")
            res = {}
            for sign in (+1, -1):
                cols = [np.flatnonzero(np.isclose(GRID_NEW, sign * c))[0] for c in abs_c]
                for name in ("diffusivities", "excess_nll", "n_time_origins", "diffusivity_sems"):
                    x = getattr(an, name)[:, cols].astype(float); y = getattr(ref, name).astype(float)
                    m = np.isfinite(x) & np.isfinite(y) & (y != 0)
                    res[f"{name}{'+' if sign > 0 else '-'}"] = {
                        "same_nan_pattern": bool(np.array_equal(np.isnan(x), np.isnan(y))),
                        "max_rel_diff": float(np.abs(x[m] / y[m] - 1).max()) if m.any() else None,
                        "median_ratio": float(np.median(x[m] / y[m])) if m.any() else None,
                        "n_compared": int(m.sum())}
            (out / "maptest.json").write_text(json.dumps(res, indent=1) + "\n")
            print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
