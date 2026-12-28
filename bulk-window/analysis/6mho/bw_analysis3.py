# interval-paper-data: copy of the SC/6-MHO bulk-window analysis script bw_analysis3.py, as run for the pooled
# 0-204 ns result (first 2 ns of each replica discarded). Everything below this header is unchanged.
# Paths in the code refer to the original working folders; see bulk-window/README.md.
# [SC/6-MHO: 3-way merge of bulk-window-6mho/analysis2/bw_analysis2.py with the changes water analysis2 -> analysis3 (extension, 2026-12-27; water/acetone text kept as provenance), 6-MHO constants and paths.]
"""(Copy of analysis2/bw_analysis2.py for the EXTENDED second run, 2026-12-27. Unchanged estimators, selection,
resampling (2000 bootstrap resamples of the 16 replicas, seed 20261219; leave-one-out jackknife). One argument,
the data TAG:
  pooled  old + 16 replicas 2-204 ns (per-replica sums ../results3/p3/reps, direct runs combined/newall/newonly)
  ext     old + 16 replicas 102-204 ns alone (sums: split c3; direct runs combined_ext/newall_ext; no maptest)
  run2    old + 16 replicas 2-102 ns from packed3 (sums: split c12) against the second-run direct runs in
          ../results2/p2 (read only): must reproduce the second-run analysis bit for bit
Writes ../tables3/<TAG>/*.tsv, ../results3/p3/analysis_<TAG>.json and bulk_table_<TAG>.npz.)

Analysis of the SECOND SC/acetone bulk-window run with the old windows (everything CRITERIA.md lists).
Analysis of the SECOND SC/6-MHO bulk-window run with the old windows (everything CRITERIA.md lists).
(Copy of bulk-window-6mho/analysis/bw_analysis.py; paths, the system and the old upper end adapted.)

Reads the PDDA runs of bw_run2.py (../results2/p2) and writes ../tables2/*.tsv and
../results2/p2/analysis.json. No PDDA estimator setting differs from rta_combined.py; the
selection is the unchanged select_profile(plateau_tolerance=0.05).

Resampling: combined and new-only maps are rebuilt from integer sums N, S per source
(old windows as one fixed block, each replica one source), D = L^2 / (12 dt S / N), which equals
PDDA's pooled estimator bit for bit (checked below against the direct runs). Bootstrap
(2000 resamples of the 16 replicas, seed 20261219) and leave-one-out jackknife re-run
select_profile on the resampled D map.

Analysis choices not fixed by CRITERIA.md (stated in the report):
  * replica SE = leave-one-out jackknife over the 16 replicas (bootstrap SD also given);
    old windows are never resampled, so in the combined estimate the replica SE covers only
    the new window's variability;
  * blocking SE of a bulk D(L) = median of PDDA's pooled blocking SEMs over the plateau points
    (no reduction for the number of points; neighbouring intervals overlap);
  * new-window-alone bulk D(L) = the spatial-plateau value of select_profile's first stage
    applied to the new-window map; where no plateau passes, the geometric median of all
    new-window positions is listed separately;
  * offsets are geometric means of D_new / D_old over the compared (L, c) cells.
"""
from __future__ import annotations

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rta_combined as rc  # noqa: E402
from bw_run3 import d_from_sums  # noqa: E402
from cache_helpers import read_diffusivity_analysis_cache  # noqa: E402
from pdda.rta import _find_maximum_width_plateau  # noqa: E402

BW = HERE.parent
P3 = BW / "results3" / "p3"
TAG = sys.argv[1]
assert TAG in ("pooled", "ext", "run2"), TAG
P2 = {"pooled": P3, "ext": P3, "run2": BW / "results2" / "p2"}[TAG]     # direct PDDA runs (read only for run2)
DIRECT = {"pooled": ("combined", "newall"), "ext": ("combined_ext", "newall_ext"), "run2": ("combined", "newall")}[TAG]
TAB = BW / "tables3" / TAG
TAB.mkdir(parents=True, exist_ok=True)
REPS = [f"r{k:02d}" for k in range(1, 17)]
W = rc.WIDTHS
POS = rc.GRID_NEW
TOL = rc.TOLERANCE
NBOOT = 2000
SEED = 20261219


def load(name, base=None):
    z = np.load((base or P2) / f"{name}.npz")
    return {k: z[k] for k in z.files}


def load_rep(r):
    """Integer sums N, S of one replica for the TAG's time range, and its D."""
    if TAG == "pooled":
        d = load(f"reps/{r}", P3)
        N, S = d["N"], d["S"]
    else:
        z = np.load(P3 / "split" / f"{r}.npz")
        key = {"ext": "c3", "run2": "c12"}[TAG]
        N, S = z[f"N{key}"], z[f"S{key}"]
    return {"N": N, "S": S, "D": d_from_sums(N, S, W)}


def sel_of(base, D):
    return replace(base, diffusivities=D).select_profile(plateau_tolerance=TOL)


def width_stage(bulk, counts, max_width=np.inf, min_width=-np.inf):
    """select_profile's second stage (rta.py 505-544), optionally on a restricted width set."""
    widths = W
    detected = np.isfinite(bulk)
    supported = detected & (counts >= 3) & (widths <= max_width) & (widths >= min_width)
    wp = _find_maximum_width_plateau(widths, bulk, supported, TOL, 4)
    if wp is None:
        return np.nan, np.nan, np.nan
    plateau, first, last = wp
    dev = np.full(widths.size, np.nan)
    dev[detected] = np.abs(bulk[detected] / plateau.value - 1.0)
    acceptable = supported & (dev <= TOL)
    while first > 0 and acceptable[first - 1]:
        first -= 1
    while last + 1 < widths.size and acceptable[last + 1]:
        last += 1
    comp = np.zeros(widths.size, bool)
    comp[first:last + 1] = acceptable[first:last + 1]
    return float(widths[comp].min()), float(widths[comp].max()), float(plateau.value)


def block_se(sel, sem):
    """Median blocking SEM over the spatial plateau points (c >= start) of each width."""
    out = np.full(W.size, np.nan)
    for i in range(W.size):
        st = sel.spatial_plateau_starts[i]
        if not np.isfinite(st):
            continue
        m = (POS >= st - 1e-9) & np.isfinite(sem[i])
        if m.any():
            out[i] = float(np.median(sem[i, m]))
    return out


def jk_se(samples):
    s = np.asarray(samples, float)
    n = s.shape[0]
    mean = np.mean(s, axis=0)
    return np.sqrt((n - 1) / n * np.sum((s - mean) ** 2, axis=0))


def gm_new_positions(D):
    """Geometric median of D over all new-window positions c >= 32.5 (per width)."""
    out = np.full(W.size, np.nan)
    for i in range(W.size):
        v = D[i, (POS >= 32.5) & np.isfinite(D[i])]
        if v.size:
            out[i] = float(np.exp(np.median(np.log(v))))
    return out


def fmt(v, nd=5):
    if v is None or (isinstance(v, float) and not np.isfinite(v)):
        return "nan"
    if isinstance(v, (bool, np.bool_)):
        return str(bool(v))
    if isinstance(v, (int, np.integer)):
        return str(int(v))
    return f"{float(v):.{nd}g}" if abs(float(v)) < 1e-3 and float(v) != 0 else f"{float(v):.{nd}f}"


def write_tsv(path, header, rows):
    path.write_text("\t".join(header) + "\n" + "".join("\t".join(fmt(x) if not isinstance(x, str) else x for x in r) + "\n" for r in rows))


def main():
    out = {}
    old, comb, newall = load("oldext", P3), load(DIRECT[0]), load(DIRECT[1])
    reps = {r: load_rep(r) for r in REPS}
    base_comb = read_diffusivity_analysis_cache(P2 / DIRECT[0] / "cache").analysis
    base_old = read_diffusivity_analysis_cache(P3 / "oldext" / "cache").analysis
    base_new = read_diffusivity_analysis_cache(P2 / DIRECT[1] / "cache").analysis
    out["tag"] = TAG
    o2 = load("oldext", BW / "results2" / "p2")
    out["oldext_equal_second_run_oldext"] = {k: bool(np.array_equal(old[k], o2[k], equal_nan=True)) for k in ("D", "sem", "N", "S", "nll")}

    # ---- consistency of the sums with the direct PDDA runs ---------------------------------
    Nn = sum(reps[r]["N"] for r in REPS); Sn = sum(reps[r]["S"] for r in REPS)
    Dc = d_from_sums(old["N"] + Nn, old["S"] + Sn, W); Dn = d_from_sums(Nn, Sn, W)
    eq = lambda a, b: bool(np.array_equal(np.isnan(a), np.isnan(b)) and np.array_equal(a[np.isfinite(a)], b[np.isfinite(b)]))
    out["sums_equal_direct"] = {"combined": eq(Dc, comb["D"]), "newall": eq(Dn, newall["D"]),
                                "combined_cache": eq(base_comb.diffusivities, comb["D"])}
    # new-only frame (x', reflection about L_z/2) against the A/B mapping: maptest
    if TAG != "ext":
        no = load("newonly")
        cols = [int(np.flatnonzero(np.isclose(POS, c))[0]) for c in no["positions"]]
        a, b = newall["D"][:, cols], no["D"]
        m = np.isfinite(a) & np.isfinite(b)
        out["maptest"] = {"same_nan": bool(np.array_equal(np.isnan(a), np.isnan(b))), "max_rel_diff": float(np.abs(a[m] / b[m] - 1).max()),
                          "D_minus_c_equals_D_plus_c": bool(np.array_equal(newall["D"], newall["D"][:, ::-1], equal_nan=True))}
    else:
        out["maptest"] = {"D_minus_c_equals_D_plus_c": bool(np.array_equal(newall["D"], newall["D"][:, ::-1], equal_nan=True))}

    # ---- selections -------------------------------------------------------------------------
    s_old, s_comb, s_new = (base_old.select_profile(plateau_tolerance=TOL), base_comb.select_profile(plateau_tolerance=TOL),
                            base_new.select_profile(plateau_tolerance=TOL))
    meta_pub = json.loads((Path.home() / "Projects/BinSizePaper/data/sc_6mho/cache/bulk_diffusivity_plot_metadata.json").read_text())
    vals = json.loads((BW / "results3" / "validate" / "validation.json").read_text())
    out["validation_old_vs_pdda_cache"] = vals
    out["published"] = meta_pub
    for name, s in (("old", s_old), ("combined", s_comb), ("new_alone", s_new)):
        out[f"selection_{name}"] = {"lower": s.minimum_bulk_width, "upper": s.maximum_bulk_width,
                                    "limiting_bulk_D": s.limiting_bulk_diffusivity, "convergence_width": s.convergence_width,
                                    "convergence_trend": s.convergence_relative_trend, "convergence_scatter": s.convergence_relative_scatter,
                                    "nll_selected_width": s.profile.interval_width, "summary": s.summary()}
    out["old_matches_published"] = bool(s_old.minimum_bulk_width == meta_pub["minimum_bulk_width"] and
                                        s_old.maximum_bulk_width == meta_pub["maximum_bulk_width"] and
                                        s_old.limiting_bulk_diffusivity == meta_pub["limiting_bulk_diffusivity"] and
                                        s_old.convergence_width == meta_pub["convergence_width"])
    # self-check of the width-stage re-implementation
    ws = width_stage(s_comb.bulk_diffusivities, s_comb.spatial_plateau_point_counts)
    out["width_stage_reimplementation_ok"] = bool(ws == (s_comb.minimum_bulk_width, s_comb.maximum_bulk_width, s_comb.limiting_bulk_diffusivity))
    ws_old = width_stage(s_old.bulk_diffusivities, s_old.spatial_plateau_point_counts)
    out["width_stage_reimplementation_ok_old"] = bool(ws_old == (s_old.minimum_bulk_width, s_old.maximum_bulk_width, s_old.limiting_bulk_diffusivity))

    # ---- jackknife and bootstrap over replicas ------------------------------------------------
    def resample(counts):
        Nr = sum(c * reps[r]["N"] for r, c in zip(REPS, counts)); Sr = sum(c * reps[r]["S"] for r, c in zip(REPS, counts))
        Dc_ = d_from_sums(old["N"] + Nr, old["S"] + Sr, W); Dn_ = d_from_sums(Nr, Sr, W)
        sc, sn = sel_of(base_comb, Dc_), sel_of(base_new, Dn_)
        return {"lower": sc.minimum_bulk_width, "upper": sc.maximum_bulk_width, "lim": sc.limiting_bulk_diffusivity,
                "bulk_c": sc.bulk_diffusivities, "bulk_n": sn.bulk_diffusivities, "gm_n": gm_new_positions(Dn_),
                "Dn": Dn_, "Dc": Dc_, "compat": sc.plateau_compatible}
    jk = [resample([0 if j == i else 1 for j in range(16)]) for i in range(16)]
    rng = np.random.default_rng(SEED)
    boot = []
    for b in range(NBOOT):
        boot.append(resample(np.bincount(rng.integers(0, 16, 16), minlength=16)))
    for name, res in (("jackknife", jk), ("bootstrap", boot)):
        lo = np.array([x["lower"] for x in res]); up = np.array([x["upper"] for x in res])
        vals_lo, n_lo = np.unique(lo[np.isfinite(lo)], return_counts=True)
        vals_up, n_up = np.unique(up[np.isfinite(up)], return_counts=True)
        pairs = {}
        for l, u in zip(lo, up):
            pairs[f"{l:g}-{u:g}"] = pairs.get(f"{l:g}-{u:g}", 0) + 1
        out[f"{name}_ends"] = {"n": len(res), "no_range": int(np.sum(~np.isfinite(lo))),
                               "lower": {f"{v:g}": int(k) for v, k in zip(vals_lo, n_lo)},
                               "upper": {f"{v:g}": int(k) for v, k in zip(vals_up, n_up)},
                               "pairs": dict(sorted(pairs.items(), key=lambda t: -t[1]))}
    ends_rows = []
    for v in W:
        bl = sum(1 for x in boot if x["lower"] == v); bu = sum(1 for x in boot if x["upper"] == v)
        jl = sum(1 for x in jk if x["lower"] == v); ju = sum(1 for x in jk if x["upper"] == v)
        if bl or bu or jl or ju or v in (s_comb.minimum_bulk_width, s_comb.maximum_bulk_width):
            ends_rows.append([float(v), bl, bl / NBOOT, bu, bu / NBOOT, jl, ju])
    write_tsv(TAB / "range_ends_resampling.tsv", ["L", "boot_lower_count", "boot_lower_frac", "boot_upper_count", "boot_upper_frac",
                                                  "jackknife_lower_count", "jackknife_upper_count"], ends_rows)
    compat_freq = np.mean([x["compat"] for x in boot], axis=0)

    # ---- bulk D(L) table ----------------------------------------------------------------------
    se_jk_c = jk_se([x["bulk_c"] for x in jk]); se_jk_n = jk_se([x["bulk_n"] for x in jk]); se_jk_gm = jk_se([x["gm_n"] for x in jk])
    sd_b_c = np.nanstd([x["bulk_c"] for x in boot], axis=0, ddof=1); sd_b_n = np.nanstd([x["bulk_n"] for x in boot], axis=0, ddof=1)
    nfin_b_c = np.sum([np.isfinite(x["bulk_c"]) for x in boot], axis=0); nfin_b_n = np.sum([np.isfinite(x["bulk_n"]) for x in boot], axis=0)
    bs_old, bs_c, bs_n = block_se(s_old, old["sem"]), block_se(s_comb, comb["sem"]), block_se(s_new, newall["sem"])
    gm_n = gm_new_positions(newall["D"])
    rows = []
    for i, L in enumerate(W):
        rows.append([float(L), s_old.bulk_diffusivities[i], bs_old[i], int(s_old.spatial_plateau_point_counts[i]), bool(s_old.plateau_compatible[i]),
                     s_new.bulk_diffusivities[i], bs_n[i], se_jk_n[i], sd_b_n[i], s_new.spatial_plateau_starts[i], int(s_new.spatial_plateau_point_counts[i]),
                     gm_n[i], se_jk_gm[i],
                     s_comb.bulk_diffusivities[i], bs_c[i], se_jk_c[i], sd_b_c[i], s_comb.spatial_plateau_starts[i], int(s_comb.spatial_plateau_point_counts[i]),
                     s_comb.relative_bulk_deviations[i], bool(s_comb.plateau_compatible[i]), compat_freq[i], int(nfin_b_c[i])])
    hdr = ["L", "old_D", "old_blockSE", "old_points", "old_compatible",
           "new_D", "new_blockSE", "new_replicaSE_jk", "new_bootSD", "new_plateau_start", "new_points",
           "new_gm_all_positions", "new_gm_replicaSE_jk",
           "comb_D", "comb_blockSE", "comb_replicaSE_jk", "comb_bootSD", "comb_plateau_start", "comb_points",
           "comb_rel_dev_from_plateau", "comb_compatible", "comb_compatible_boot_frac", "comb_boot_finite"]
    write_tsv(TAB / "bulk_D_vs_L.tsv", hdr, rows)
    np.savez(P3 / f"bulk_table_{TAG}.npz", L=W, old=s_old.bulk_diffusivities, old_bse=bs_old, new=s_new.bulk_diffusivities, new_bse=bs_n, new_jk=se_jk_n,
             comb=s_comb.bulk_diffusivities, comb_bse=bs_c, comb_jk=se_jk_c, gm_n=gm_n, gm_n_jk=se_jk_gm,
             comb_compat=s_comb.plateau_compatible, old_compat=s_old.plateau_compatible)

    # ---- lower end ---------------------------------------------------------------------------
    lim_jk = jk_se([x["lim"] for x in jk])
    lo_c, lo_o = s_comb.minimum_bulk_width, s_old.minimum_bulk_width
    ic, io = int(np.flatnonzero(W == lo_c)[0]), int(np.flatnonzero(W == lo_o)[0])
    rel_dev_jk = jk_se([x["bulk_c"][ic] / x["lim"] - 1 for x in jk])
    OU = float(s_old.maximum_bulk_width)   # widest width the old-window analysis admits (11 A for 6-MHO)
    attrib = {
        "combined_all_widths": width_stage(s_comb.bulk_diffusivities, s_comb.spatial_plateau_point_counts),
        f"combined_widths_le_{OU:g}": width_stage(s_comb.bulk_diffusivities, s_comb.spatial_plateau_point_counts, max_width=OU),
        "combined_widths_le_11": width_stage(s_comb.bulk_diffusivities, s_comb.spatial_plateau_point_counts, max_width=11.0),
        f"old_widths_le_{OU:g}_plus_combined_above": width_stage(
            np.where(W <= OU, s_old.bulk_diffusivities, s_comb.bulk_diffusivities),
            np.where(W <= OU, s_old.spatial_plateau_point_counts, s_comb.spatial_plateau_point_counts)),
        f"combined_le_{OU:g}_plus_old_above": width_stage(
            np.where(W <= OU, s_comb.bulk_diffusivities, s_old.bulk_diffusivities),
            np.where(W <= OU, s_comb.spatial_plateau_point_counts, s_old.spatial_plateau_point_counts)),
        "old_all_widths": width_stage(s_old.bulk_diffusivities, s_old.spatial_plateau_point_counts),
    }
    tau = lambda L, D: L ** 2 / (12.0 * D)
    D_lo_c, D_lo_o = s_comb.bulk_diffusivities[ic], s_old.bulk_diffusivities[io]
    D_c_at_old_lo = s_comb.bulk_diffusivities[io]
    out["lower_end"] = {
        "old": {"L": lo_o, "bulk_D": D_lo_o, "blockSE": bs_old[io], "limiting": s_old.limiting_bulk_diffusivity,
                "rel_dev_from_limiting": D_lo_o / s_old.limiting_bulk_diffusivity - 1,
                "tau_ps": tau(lo_o, D_lo_o), "tau_blockSE_ps": tau(lo_o, D_lo_o) * bs_old[io] / D_lo_o},
        "combined": {"L": lo_c, "bulk_D": D_lo_c, "blockSE": bs_c[ic], "replicaSE_jk": se_jk_c[ic], "bootSD": sd_b_c[ic],
                     "limiting": s_comb.limiting_bulk_diffusivity, "limiting_replicaSE_jk": lim_jk,
                     "rel_dev_from_limiting": D_lo_c / s_comb.limiting_bulk_diffusivity - 1, "rel_dev_replicaSE_jk": rel_dev_jk,
                     "tau_ps": tau(lo_c, D_lo_c), "tau_blockSE_ps": tau(lo_c, D_lo_c) * bs_c[ic] / D_lo_c,
                     "tau_replicaSE_ps": tau(lo_c, D_lo_c) * se_jk_c[ic] / D_lo_c},
        "combined_at_old_lower_end": {"L": lo_o, "bulk_D": D_c_at_old_lo, "blockSE": bs_c[io], "replicaSE_jk": se_jk_c[io],
                                      "rel_dev_from_combined_limiting": D_c_at_old_lo / s_comb.limiting_bulk_diffusivity - 1,
                                      "rel_dev_replicaSE_jk": jk_se([x["bulk_c"][io] / x["lim"] - 1 for x in jk]),
                                      "change_vs_old": D_c_at_old_lo / D_lo_o - 1},
        "new_alone_at_lower_ends": {f"{lo_o:g}": [s_new.bulk_diffusivities[io], bs_n[io], se_jk_n[io]],
                                    f"{lo_c:g}": [s_new.bulk_diffusivities[ic], bs_n[ic], se_jk_n[ic]]},
        "attribution_width_stage": {k: {"lower": v[0], "upper": v[1], "limiting": v[2]} for k, v in attrib.items()},
        "threshold_lower_D": (1 - TOL) * s_comb.limiting_bulk_diffusivity,
        "threshold_lower_D_old": (1 - TOL) * s_old.limiting_bulk_diffusivity,
    }

    # ---- position pattern inside the new window ------------------------------------------------
    pos_rows, corr_rows = [], []
    cpos = POS >= 32.5
    for i, L in enumerate(W):
        M = np.array([np.log(reps[r]["D"][i, cpos]) for r in REPS])
        ok = np.all(np.isfinite(M), axis=0)
        cs = POS[cpos][ok]
        if cs.size < 3:
            continue
        M = M[:, ok]
        R = np.corrcoef(M)
        off = R[np.triu_indices(16, 1)]
        odd = d_from_sums(sum(reps[r]["N"] for r in REPS[0::2]), sum(reps[r]["S"] for r in REPS[0::2]), W)[i, cpos][ok]
        even = d_from_sums(sum(reps[r]["N"] for r in REPS[1::2]), sum(reps[r]["S"] for r in REPS[1::2]), W)[i, cpos][ok]
        pooled = newall["D"][i, cpos][ok]
        slope = np.polyfit(cs, np.log(pooled), 1)[0] * (cs[-1] - cs[0])
        slope_jk = jk_se([np.polyfit(cs, np.log(x["Dn"][i, cpos][ok]), 1)[0] * (cs[-1] - cs[0]) for x in jk])
        # pattern in the outer part only (c >= 38 A, the region of the bulk plateau)
        outer = cs >= 38.0
        r_outer = np.nan
        if outer.sum() >= 3:
            Ro = np.corrcoef(M[:, outer]); r_outer = float(np.mean(Ro[np.triu_indices(16, 1)]))
        relscat = float(np.std(M - M.mean(axis=1, keepdims=True), axis=0, ddof=1).mean())
        corr_rows.append([float(L), int(cs.size), cs[0], cs[-1], float(np.mean(off)), float(np.median(off)),
                          float(np.corrcoef(np.log(odd), np.log(even))[0, 1]), r_outer, float(np.expm1(slope)), float(slope_jk), relscat])
        for j, c in enumerate(cs):
            col = int(np.flatnonzero(np.isclose(POS, c))[0])
            pos_rows.append([float(L), float(c), pooled[j], newall["sem"][i, col], jk_se([x["Dn"][i, col] for x in jk]),
                             float(np.exp(np.std(M[:, j], ddof=1) / np.sqrt(16)) - 1), comb["D"][i, col], old["D"][i, col]])
    write_tsv(TAB / "new_window_position_pattern.tsv",
              ["L", "n_positions", "c_min", "c_max", "mean_pairwise_r", "median_pairwise_r", "r_odd_vs_even_halves",
               "mean_pairwise_r_c>=38", "rel_change_over_window(linear fit)", "replicaSE_jk(log slope*span)", "mean_rel_replica_scatter_per_position"],
              corr_rows)
    write_tsv(TAB / "new_window_D_vs_position.tsv",
              ["L", "c", "D_new", "blockSE", "replicaSE_jk", "rel_SE_replica_scatter", "D_combined", "D_old"], pos_rows)

    # ---- agreement with old windows 1 and 7 at 37-42 A, L <= 8 A ---------------------------------
    agree = {}
    o1, o7 = load("old1", P3), load("old7", P3)
    cells = (W[:, None] <= 8.0) & (POS[None, :] >= 37.0 - 1e-9) & (POS[None, :] <= 42.0 + 1e-9)
    ag_rows = []
    for name, ref in (("old1", o1), ("old7", o7), ("old_pooled", old)):
        m = cells & np.isfinite(ref["D"]) & np.isfinite(newall["D"])
        lr = np.log(newall["D"][m] / ref["D"][m])
        off = float(np.expm1(lr.mean()))
        se_new = float(jk_se([np.log(x["Dn"][m] / ref["D"][m]).mean() for x in jk]))
        se_old = float(np.mean(ref["sem"][m] / ref["D"][m]))
        se = float(np.hypot(se_new, se_old))
        agree[name] = {"cells": int(m.sum()), "offset": off, "SE_new_jk": se_new, "SE_old_block_fullcorr": se_old, "SE": se,
                       "z": float(lr.mean() / se), "mismatch_gt_3pct": bool(abs(off) > 0.03)}
        for i, L in enumerate(W):
            mi = m[i]
            if mi.any():
                lri = np.log(newall["D"][i, mi] / ref["D"][i, mi])
                se_n = float(jk_se([np.log(x["Dn"][i, mi] / ref["D"][i, mi]).mean() for x in jk]))
                se_o = float(np.mean(ref["sem"][i, mi] / ref["D"][i, mi]))
                ag_rows.append([name, float(L), int(mi.sum()), float(np.expm1(lri.mean())), se_n, se_o, float(lri.mean() / np.hypot(se_n, se_o))])
    out["agreement_37_42_L_le_8"] = agree
    write_tsv(TAB / "agreement_old_windows_37_42.tsv", ["reference", "L", "cells", "offset_new_vs_old", "SE_new_jk", "SE_old_block", "z"], ag_rows)

    # ---- agreement with the old estimates for L <= 11 A -----------------------------------------
    rows = []
    for i, L in enumerate(W):
        if L > 11.0:
            continue
        m = np.isfinite(old["D"][i]) & np.isfinite(newall["D"][i]) & (POS >= 0)
        if m.any():
            lr = np.log(newall["D"][i, m] / old["D"][i, m])
            se_n = float(jk_se([np.log(x["Dn"][i, m] / old["D"][i, m]).mean() for x in jk]))
            se_o = float(np.mean(old["sem"][i, m] / old["D"][i, m]))
            pos_off, pos_se, pos_z, ncell = float(np.expm1(lr.mean())), se_n, float(lr.mean() / np.hypot(se_n, se_o)), int(m.sum())
            cmin, cmax = float(POS[m].min()), float(POS[m].max())
        else:
            pos_off = pos_se = pos_z = cmin = cmax = np.nan; ncell = 0
        bo, bn, bc = s_old.bulk_diffusivities[i], s_new.bulk_diffusivities[i], s_comb.bulk_diffusivities[i]
        z_new_old = (bn - bo) / np.hypot(se_jk_n[i], bs_old[i]) if np.isfinite(bn) and np.isfinite(bo) else np.nan
        mm = np.isfinite(old["D"][i]) & np.isfinite(comb["D"][i])
        comb_vs_old_pos = float(np.expm1(np.abs(np.log(comb["D"][i, mm] / old["D"][i, mm])).max())) if mm.any() else np.nan
        rows.append([float(L), bo, bs_old[i], bn, se_jk_n[i], bn / bo - 1 if np.isfinite(bn) else np.nan, z_new_old,
                     bc, bc / bo - 1 if np.isfinite(bc) and np.isfinite(bo) else np.nan, (bc - bo) / bs_old[i] if np.isfinite(bc) and np.isfinite(bo) else np.nan,
                     ncell, cmin, cmax, pos_off, pos_se, pos_z, comb_vs_old_pos])
    write_tsv(TAB / "agreement_old_L_le_11.tsv",
              ["L", "old_bulk_D", "old_blockSE", "new_bulk_D", "new_replicaSE_jk", "new/old-1", "z_new_vs_old",
               "comb_bulk_D", "comb/old-1", "(comb-old)/old_blockSE",
               "overlap_cells", "overlap_c_min", "overlap_c_max", "overlap_offset_new_vs_old", "overlap_SE_new_jk", "overlap_z",
               "max_|comb/old-1|_any_position"], rows)

    out["boot_lower_raw"] = [float(x["lower"]) for x in boot]
    out["boot_upper_raw"] = [float(x["upper"]) for x in boot]
    out["boot_lim_raw"] = [float(x["lim"]) for x in boot]
    at_lo = lambda x: float(x["bulk_c"][int(np.flatnonzero(W == x["lower"])[0])]) if np.isfinite(x["lower"]) else float("nan")
    out["boot_D_at_lower_raw"] = [at_lo(x) for x in boot]
    out["jackknife_lower_raw"] = [float(x["lower"]) for x in jk]
    out["jackknife_D_at_lower_raw"] = [at_lo(x) for x in jk]
    (P3 / f"analysis_{TAG}.json").write_text(json.dumps(out, indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else str(o)) + "\n")
    print(json.dumps({k: out[k] for k in ("sums_equal_direct", "maptest", "selection_old", "selection_combined", "selection_new_alone",
                                          "old_matches_published", "width_stage_reimplementation_ok", "jackknife_ends", "bootstrap_ends",
                                          "lower_end", "agreement_37_42_L_le_8")}, indent=1, default=float))


if __name__ == "__main__":
    main()
