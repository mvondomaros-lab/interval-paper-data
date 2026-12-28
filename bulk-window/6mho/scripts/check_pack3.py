"""[SC/6-MHO: copy of bulk-window-water/cluster3/check_pack3.py (= acetone cluster3/check_pack3.py plus the changes of
cluster/second6mho/check_pack2.py: record of segNNN.failN folders, DONE lines, NAMD starts per kept log) with BOX = 95.143797
(6-MHO, as in cluster/second6mho/check_pack2.py and encode2.py) and test_analysis.py = copy of the 6-MHO cluster/test_analysis.py
(permeant = 6-MHO, heavy atoms mass > 2). Water/acetone text below is kept as provenance.]

(Copy of cluster/check_pack2.py for the EXTENDED second run, 2026-12-27: NSEG 3 -> 6, i.e. seg001-006,
0-204 ns; seg004 chains from the replica's own seg003. Otherwise unchanged except: md5 of chained input files
and the matched "Restarted abf bias" line are recorded; total check is steps 0..NSEG*NSTEPS.)

Technical check, packing and compact encoding of one replica of the SECOND SC/acetone bulk-window run.

Reads only (prod2, first-run prod, pool2, starts2, templates2); writes only into new folders.

Per segment s = 1..3 of <prod2>/<rep>:
  DONE / NAMD log: WallClock, error lines, warnings, ENERGY temperature (TEMP column via ETITLE),
    state file loaded and ABF restart step;
  md.namd: firsttimestep, chaining (seg 1: starts2/<rep>.coor/.xsc = copies of first-run seg003 end,
    pool2/<rep>.colvars.state; seg s>1: own seg s-1 run.coor/.xsc/.colvars.state), no binVelocities,
    colvars.in identical to templates2/colvars_prod.in;
  box: every run.xst line and run.xsc equal to the input .xsc (NVT);
  run.colvars.traj: steps first..first+N contiguous, join to previous segment, x range vs walls,
    crossings of L/2, largest |dx|; applied force at the first step vs the gradient that was loaded
    (seg 1: pooled first-run gradient; seg s>1: own seg s-1 end gradient) in the bin of x(first);
  ABF counts: run.count(s) - run.count(s-1) (s = 1: pooled counts) per bin >= 0; sum vs steps and
    vs a histogram of x over the segment (no double counting); state samples/gradient vs run.count/grad;
  ABF gradient drift: rms / max |g_end(s) - g_pooled| over all bins and over the bins inside the walls;
  DCD frames: x from coordinates vs Colvars x; acetone-membrane minimum distances (all atoms; heavy
    atoms), MEMB heavy atoms within 4.5 A of an acetone heavy atom, outermost MEMB heavy atom on the
    acetone side (|z - z_ref|), so that "in or at the membrane" can be judged;
  applied force: rms per 1 ns block in bulk (37 <= x' <= L_z - 37 A).
Then: packed float64 x' (steps 0..NSEG*17e6, join lines dropped) -> <packed>/<rep>.npy, and the compact
estimator-exact encoding (encode2.py) -> <compact>/<rep>.npz.

Usage: python check_pack2.py <prod2> <first-run prod> <pool2> <starts2> <psf> <colvars template>
                              <packed dir> <compact dir> <results dir> <rep>
"""
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_analysis import DCD, groups, psf_masses  # noqa: E402
import encode2  # noqa: E402  (unchanged copy of cluster/encode2.py)

BOX = 95.143797
HALF = BOX / 2
LOWER, UPPER = 32.0, BOX - 32.0
NSTEPS, NSEG = 17_000_000, 6
ERR = re.compile(r"^(ERROR|FATAL)|^colvars: Error|Colvars error|FATAL ERROR|Charm\+\+ fatal error|EXITING|\bnan\b|\bNaN\b")


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def grid_file(p):
    lines = Path(p).read_text().splitlines()
    head = lines[1].split()[1:]
    a = np.array([l.split() for l in lines if l.strip() and not l.startswith("#")], float)
    return (float(head[0]), float(head[1]), int(head[2])), a[:, 0], a[:, 1]


def state_abf(p):
    t = Path(p).read_text()
    m = re.search(r"\nsamples\n(.*?)\n\ngradient\n(.*?)\n\}", t, re.S)
    return np.array(m.group(1).split(), float), np.array(m.group(2).split(), float)


def xsc_abc(p):
    v = [l for l in Path(p).read_text().splitlines() if l.strip() and not l.startswith("#")][-1].split()
    return [float(u) for u in v[1:10]]


def psf_cols(path):
    lines = Path(path).read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if "!NATOM" in l)
    n = int(lines[i].split()[0])
    rows = [lines[i + 1 + k].split() for k in range(n)]
    return np.array([r[1] for r in rows]), np.array([r[3] for r in rows])


def log_check(path):
    temps, steps, errors, warnings = [], [], [], {}
    wallclock, state, restart, et, restart_line = None, None, None, None, None
    for line in open(path, errors="replace"):
        if line.startswith("ETITLE:") and et is None:
            et = line.split()
        elif line.startswith("ENERGY:"):
            f = line.split()
            steps.append(int(f[1])); temps.append(float(f[et.index("TEMP")]))
        elif line.startswith("WallClock:"):
            wallclock = float(line.split()[1])
        elif line.lower().startswith("warning"):
            warnings[line.strip()] = warnings.get(line.strip(), 0) + 1
        m = re.search(r'colvars: Loading state from text file "([^"]+)"', line)
        if m:
            state = m.group(1)
        m = re.search(r"Restarted abf bias .* with step number (\d+)", line)
        if m:
            restart = int(m.group(1)); restart_line = line.strip()
        if ERR.search(line) and not line.startswith("ENERGY:"):
            errors.append(line.strip())
    t = np.array(temps)
    return {"wallclock_s": wallclock, "n_error_lines": len(errors), "errors": errors[:5], "warnings": warnings,
            "state_loaded": state, "abf_restart_step": restart, "abf_restart_line": restart_line, "energy_first_step": steps[0],
            "energy_last_step": steps[-1], "n_energy": len(steps), "T_mean_all": float(t.mean()),
            "T_mean_after_first": float(t[1:].mean()), "T_min": float(t.min()), "T_max": float(t.max())}


def main(prod2, prod1, pool, starts, psf, cvin, packed, compact, results, rep):
    prod2, prod1, pool, starts = map(Path, (prod2, prod1, pool, starts))
    packed, compact, results = map(Path, (packed, compact, results))
    for d in (packed, compact, results / "checks", results / "abf" / rep, results / "contacts"):
        d.mkdir(parents=True, exist_ok=True)
    summ = json.loads((pool / "pool_summary.json").read_text())
    srep = summ["replicas"][rep]
    (glo, gw, gn), centres, NP = grid_file(pool / "pooled.count")
    _, _, GP = grid_file(pool / "pooled.grad")
    inwall = (centres >= LOWER) & (centres <= UPPER)
    binof = lambda x: int(np.floor((x - glo) / gw))
    m = psf_masses(psf)
    segid, resn = psf_cols(psf)
    main_i, ref_i = groups(cvin)
    memb = np.flatnonzero(segid == "MEMB")
    memb_h = memb[m[memb] > 2.0]
    sol_h = main_i[m[main_i] > 2.0]
    tmd5 = md5(cvin)

    res = {"replica": rep, "segments": []}
    # inputs of segment 1
    ps = pool / f"{rep}.colvars.state"
    n_ps, g_ps = state_abf(ps)
    fr = prod1 / rep / f"seg{summ['segment']:03d}"
    res["seg1_inputs"] = {
        "pooled_state_md5_ok": md5(ps) == srep["pooled_state_md5"],
        "pooled_state_samples_equal_pooled_count": bool(np.array_equal(n_ps, NP)),
        "pooled_state_grad_max_abs_diff_vs_pooled_grad": float(np.abs(g_ps - GP).max()),
        "pooled_count_equals_sum_of_first_run_replicas": int(NP.sum()) == summ["pooled"]["count_sum"],
        "start_coor_md5_equals_first_run_seg003": md5(starts / f"{rep}.coor") == srep["coor_md5"] == md5(fr / "run.coor"),
        "start_xsc_md5_equals_first_run_seg003": md5(starts / f"{rep}.xsc") == srep["xsc_md5"] == md5(fr / "run.xsc"),
        "first_run_state_unchanged": md5(fr / "run.colvars.state") == srep["state_md5"],
        "first_run_end_x_state": srep["x_end"],
    }
    with open(fr / "run.colvars.traj", "rb") as f:
        f.seek(-4096, 2)
        last1 = [l for l in f.read().decode().splitlines() if l.strip() and not l.startswith("#")][-1].split()
    res["seg1_inputs"]["first_run_last_traj_step"] = int(last1[0])
    res["seg1_inputs"]["first_run_last_traj_x"] = float(last1[1])
    box_in = xsc_abc(starts / f"{rep}.xsc")
    # folders moved aside by run_task2.sh after an interrupted segment: recorded, never read for the data
    fails = []
    for fd in sorted((prod2 / rep).glob("seg*.fail*")):
        files = sorted(p for p in fd.iterdir() if p.is_file())
        tl = fd / "run.colvars.traj"
        data_lines = sum(1 for l in open(tl) if l.strip() and not l.startswith("#")) if tl.exists() else None
        keep = prod2 / rep / fd.name.split(".")[0]
        kept_files = [p for p in keep.iterdir() if p.is_file()]
        fails.append({"dir": fd.name, "files": [p.name for p in files], "max_mtime": max(p.stat().st_mtime for p in files),
                      "traj_data_lines": data_lines, "kept_dir": keep.name,
                      "kept_min_mtime": min(p.stat().st_mtime for p in kept_files),
                      "fail_older_than_every_kept_file": max(p.stat().st_mtime for p in files) < min(p.stat().st_mtime for p in kept_files),
                      "log_wallclock": any(l.startswith("WallClock:") for l in open(fd / "run.log", errors="replace")) if (fd / "run.log").exists() else None})
    res["fail_dirs"] = fails
    res["done_lines"] = {f"seg{s:03d}": (prod2 / rep / f"seg{s:03d}" / "DONE").read_text().strip() for s in range(1, NSEG + 1)}
    res["namd_starts_in_kept_logs"] = {f"seg{s:03d}": sum(1 for l in open(prod2 / rep / f"seg{s:03d}" / "run.log", errors="replace")
                                                          if l.startswith("Info: NAMD ")) for s in range(1, NSEG + 1)}

    prev_n, prev_g, prev_last = NP, GP, None
    xs, fas, sts = [], [], []
    contacts = {k: [] for k in ("step", "x_coords", "x_colvars", "dmin", "dmin_heavy", "n_heavy_4p5", "closest_resname",
                                "zext_max", "zext_p999")}
    for s in range(1, NSEG + 1):
        seg = prod2 / rep / f"seg{s:03d}"
        first = (s - 1) * NSTEPS
        r = {"segment": s, "done": (seg / "DONE").read_text().strip() if (seg / "DONE").exists() else None}
        r["log"] = log_check(seg / "run.log")
        txt = (seg / "md.namd").read_text()
        get = lambda k: (re.search(rf"^{k}\s+(\S+)", txt, re.M) or [None, None])[1]
        if s == 1:
            want = (str(starts / f"{rep}.coor"), str(starts / f"{rep}.xsc"), str(ps))
        else:
            p = prod2 / rep / f"seg{s - 1:03d}"
            want = (str(p / "run.coor"), str(p / "run.xsc"), str(p / "run.colvars.state"))
        r["config"] = {"firsttimestep_ok": int(get("firsttimestep")) == first, "run_steps_ok": int(get("run")) == NSTEPS,
                       "chain_ok": (get("binCoordinates"), get("extendedSystem"), get("colvarsInput")) == want,
                       "state_loaded_ok": r["log"]["state_loaded"] == want[2],
                       "abf_restart_step_ok": r["log"]["abf_restart_step"] == first,
                       "no_binVelocities": get("binVelocities") is None, "temperature": get("temperature"),
                       "seed": get("seed"), "colvars_in_equals_template": md5(seg / "colvars.in") == tmd5,
                       "input_md5": {k: md5(v) for k, v in zip(("coor", "xsc", "state"), want)}}
        # box
        xst = [l.split()[1:10] for l in (seg / "run.xst").read_text().splitlines() if l.strip() and not l.startswith("#")]
        r["box"] = {"xst_lines": len(xst), "all_xst_equal_input": all([float(u) for u in v] == box_in for v in xst),
                    "run_xsc_equal_input": xsc_abc(seg / "run.xsc") == box_in}
        # traj
        a = np.loadtxt(seg / "run.colvars.traj", comments="#", usecols=(0, 1, 3, 4))
        st, x, fa, ew = a[:, 0].astype(np.int64), a[:, 1], a[:, 2], a[:, 3]
        del a
        r["traj"] = {"first_step": int(st[0]), "last_step": int(st[-1]), "lines": int(st.size),
                     "contiguous": bool(np.array_equal(st, np.arange(first, first + NSTEPS + 1)))}
        x0, fa0 = float(x[0]), float(fa[0])
        b0 = binof(x0)
        r["first_step"] = {"x0": x0, "fa0": fa0, "bin": b0, "loaded_grad_at_bin": float(prev_g[b0]),
                           "loaded_count_at_bin": int(prev_n[b0]), "fa0_minus_loaded_grad": fa0 - float(prev_g[b0]),
                           "wall_energy0": float(ew[0])}
        if s == 1:
            r["first_step"]["x0_minus_first_run_last_x"] = x0 - float(last1[1])
            r["first_step"]["x0_minus_first_run_state_x"] = x0 - srep["x_end"]
            r["first_step"]["own_first_run_grad_at_bin"] = float(grid_file(fr / "run.grad")[2][b0])
        else:
            r["traj"]["join_step_equal"] = int(st[0]) == prev_last[0]
            r["traj"]["join_abs_dx"] = abs(x0 - prev_last[1])
        prev_last = (int(st[-1]), float(x[-1]))
        if s > 1:
            st_u, x_u, fa_u = st[1:], x[1:], fa[1:]
        else:
            st_u, x_u, fa_u = st, x, fa
        dx = np.abs(np.diff(x))
        cross = np.count_nonzero(np.sign(x[1:] - HALF) != np.sign(x[:-1] - HALF))
        r["traj"].update({"x_min": float(x.min()), "x_max": float(x.max()), "max_abs_dx": float(dx.max()),
                          "steps_below_lower_wall": int((x < LOWER).sum()), "steps_above_upper_wall": int((x > UPPER).sum()),
                          "max_wall_energy": float(ew.max()), "crossings_half": int(cross), "frac_above_half": float(np.mean(x > HALF))})
        # counts
        _, _, n_end = grid_file(seg / "run.count")
        _, _, g_end = grid_file(seg / "run.grad")
        n_st, g_st = state_abf(seg / "run.colvars.state")
        dn = n_end - prev_n
        ingrid = lambda v: v[(v >= glo) & (v < glo + gn * gw)]
        h_a = np.bincount(((ingrid(x[:-1]) - glo) / gw).astype(int), minlength=gn)   # steps first .. first+N-1
        h_b = np.bincount(((ingrid(x[1:]) - glo) / gw).astype(int), minlength=gn)    # steps first+1 .. first+N
        r["abf_counts"] = {"increment_sum": int(dn.sum()), "increment_min": int(dn.min()),
                           "steps_in_grid_first_to_last-1": int(h_a.sum()), "steps_in_grid_first+1_to_last": int(h_b.sum()),
                           "max_abs_bin_diff_vs_hist_first_to_last-1": int(np.abs(dn - h_a).max()),
                           "max_abs_bin_diff_vs_hist_first+1_to_last": int(np.abs(dn - h_b).max()),
                           "end_total": int(n_end.sum()), "loaded_total": int(prev_n.sum()),
                           "state_samples_equal_count": bool(np.array_equal(n_st, n_end)),
                           "state_grad_max_abs_diff_vs_grad": float(np.abs(g_st - g_end).max())}
        # gradient drift
        d = g_end - GP
        dp = g_end - prev_g
        r["abf_drift"] = {"rms_vs_pooled_all_bins": float(np.sqrt(np.mean(d ** 2))), "max_abs_vs_pooled_all_bins": float(np.abs(d).max()),
                          "rms_vs_pooled_inside_walls": float(np.sqrt(np.mean(d[inwall] ** 2))),
                          "max_abs_vs_pooled_inside_walls": float(np.abs(d[inwall]).max()),
                          "rms_vs_start_of_segment_inside_walls": float(np.sqrt(np.mean(dp[inwall] ** 2))),
                          "own_fraction_of_samples_median_inside_walls": float(np.median(1 - NP[inwall] / n_end[inwall])),
                          "pooled_grad_rms_inside_walls": float(np.sqrt(np.mean(GP[inwall] ** 2)))}
        for f in ("run.grad", "run.count", "run.pmf"):
            shutil.copy2(seg / f, results / "abf" / rep / f"seg{s:03d}.{f[4:]}")
        prev_n, prev_g = n_end, g_end
        # DCD frames
        D = DCD(seg / "run.dcd")
        dev = []
        for k in range(D.nf):
            xyz, box = D.frame(k)
            stp = D.istart + k * D.nsavc
            zm = np.average(xyz[main_i, 2], weights=m[main_i]); zr = np.average(xyz[ref_i, 2], weights=m[ref_i])
            dz = zm - zr; dz -= box[2] * np.round(dz / box[2]); xc = float(np.mod(dz, box[2]))
            j = stp - first
            xcv = float(x[j]) if 0 <= j < x.size and st[j] == stp else np.nan
            dev.append(abs(xc - xcv))
            dd = xyz[memb][None, :, :] - xyz[main_i][:, None, :]
            dd -= box * np.round(dd / box)
            rr = np.sqrt((dd ** 2).sum(-1))
            dh = xyz[memb_h][None, :, :] - xyz[sol_h][:, None, :]
            dh -= box * np.round(dh / box)
            rh = np.sqrt((dh ** 2).sum(-1))
            zz = xyz[memb_h, 2] - zr; zz -= box[2] * np.round(zz / box[2])
            side = zz * np.sign(dz)
            for key, v in (("step", stp), ("x_coords", xc), ("x_colvars", xcv), ("dmin", rr.min()), ("dmin_heavy", rh.min()),
                           ("n_heavy_4p5", int((rh.min(axis=0) < 4.5).sum())),
                           ("closest_resname", resn[memb_h[np.argmin(rh.min(axis=0))]]),
                           ("zext_max", side.max()), ("zext_p999", np.percentile(side, 99.9))):
                contacts[key].append(v)
        r["dcd"] = {"frames": D.nf, "istart": D.istart, "nsavc": D.nsavc,
                    "max_abs_x_colvars_minus_coords": float(np.nanmax(dev)), "compared": int(np.isfinite(dev).sum())}
        res["segments"].append(r)
        xs.append(x_u); fas.append(fa_u); sts.append(st_u)
        print(json.dumps({k: v for k, v in r.items() if k != "log"}, default=str), flush=True)

    st = np.concatenate(sts); x = np.concatenate(xs); fa = np.concatenate(fas)
    del xs, fas, sts
    # applied force per 1 ns block in bulk
    nb = 500_000
    blocks = st // nb
    bulk = (x >= 37.0) & (x <= BOX - 37.0)
    nbk = int(blocks.max()) + 1
    cnt = np.bincount(blocks[bulk], minlength=nbk)
    ss = np.bincount(blocks[bulk], weights=fa[bulk] ** 2, minlength=nbk)
    rms_fa = np.where(cnt > 0, np.sqrt(ss / np.maximum(cnt, 1)), np.nan)
    # contacts table
    c = {k: np.array(v) for k, v in contacts.items()}
    np.savez(results / "contacts" / f"{rep}.npz", rms_fa_bulk_1ns=rms_fa, **c)
    xa = np.minimum(c["x_coords"], BOX - c["x_coords"])          # distance from the membrane centre, |x|
    res["contacts"] = {"frames": int(xa.size), "min_dmin_all_atoms": float(c["dmin"].min()), "min_dmin_heavy": float(c["dmin_heavy"].min()),
                       "frac_frames_heavy_contact_lt_4p5": float(np.mean(c["dmin_heavy"] < 4.5)),
                       "frac_frames_heavy_contact_lt_4p5_beyond_36A": float(np.mean((c["dmin_heavy"] < 4.5) & (xa > 36.0))),
                       "max_abs_x_with_heavy_contact": float(xa[c["dmin_heavy"] < 4.5].max()) if np.any(c["dmin_heavy"] < 4.5) else None,
                       "min_abs_x": float(xa.min()), "max_zext_max": float(c["zext_max"].max()),
                       "min_abs_x_minus_zext_max": float((xa - c["zext_max"]).min()),
                       "frames_acetone_COM_inside_outermost_membrane_atom": int(np.sum(xa < c["zext_max"]))}
    res["total"] = {"steps_contiguous_0_to_NSEGxNSTEPS": bool(np.array_equal(st, np.arange(0, NSEG * NSTEPS + 1))), "NSEG": NSEG,
                    "x_min": float(x.min()), "x_max": float(x.max()), "max_abs_dx": float(np.abs(np.diff(x)).max()),
                    "crossings_half": int(np.count_nonzero(np.sign(x[1:] - HALF) != np.sign(x[:-1] - HALF))),
                    "frac_time_x_lt_33": float(np.mean(x < 33.0)), "frac_time_x_gt_UPPER_minus_1": float(np.mean(x > UPPER - 1.0)),
                    "rms_fa_bulk_first_1ns": float(rms_fa[0]), "rms_fa_bulk_last_1ns": float(rms_fa[-1])}
    ok = res["total"]["steps_contiguous_0_to_NSEGxNSTEPS"] and x.min() >= LOWER - 1 and x.max() <= UPPER + 1 and res["total"]["max_abs_dx"] < 1.0
    res["pack_ok"] = bool(ok)
    (results / "checks" / f"{rep}.json").write_text(json.dumps(res, indent=1, default=str) + "\n")
    if not ok:
        print("pack check failed", flush=True)
        sys.exit(1)
    np.save(packed / f"{rep}.npy", x)
    del st, fa
    info = encode2.encode(x, packed / f"{rep}.npy", compact / f"{rep}.npz")
    print(json.dumps(info), flush=True)
    if not info["ok"]:
        sys.exit(1)


if __name__ == "__main__":
    main(*sys.argv[1:11])
