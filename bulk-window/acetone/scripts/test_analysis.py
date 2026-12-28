"""Phase-1 checks of the periodic colvar, walls and ABF (bulk-window-acetone).

For each run directory given: parse run.colvars.traj; if run.dcd exists, recompute
x = wrap_[0,L)(minimum-image z_COM(permeant) - z_COM(membrane heavy atoms)) from every frame and
compare with Colvars x at the same step; count crossings of L/2; largest per-step change of x;
wall-force check against the analytic harmonic wall (k = 5.0 / 0.1^2 kcal/mol/A^2);
force continuity across L/2 (applied and total force binned on both sides).

Usage: python test_analysis.py <psf> <colvars_published_groups.in> <out.tsv> <lower> <upper> <run dir>...
"""
import re
import sys
from pathlib import Path

import numpy as np

BOX = 95.143797
HALF = BOX / 2
KWALL = 5.0 / 0.1 ** 2


def psf_masses(path):
    lines = Path(path).read_text().splitlines()
    i = next(k for k, l in enumerate(lines) if "!NATOM" in l)
    n = int(lines[i].split()[0])
    return np.array([float(lines[i + 1 + k].split()[7]) for k in range(n)])


def groups(path):
    t = Path(path).read_text()
    get = lambda k: np.array([int(v) for v in re.search(k + r"\s*\{\s*atomNumbers\s*\{([^}]*)\}", t).group(1).split()]) - 1
    return get("main"), get("ref")


def read_traj(path):
    header, rows = None, []
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                header = line[1:].split()
                continue
            if line.strip():
                rows.append(line.split())
    a = np.array(rows, dtype=float)
    return {k: a[:, j] for j, k in enumerate(header)}


class DCD:
    def __init__(self, path):
        self.buf = np.memmap(path, dtype=np.uint8, mode="r")
        h = np.frombuffer(self.buf[:92], "<i4")
        assert h[0] == 84 and bytes(self.buf[4:8]) == b"CORD"
        self.nset, self.istart, self.nsavc = int(h[2]), int(h[3]), int(h[4])  # h[1] is 'CORD'
        assert h[12] == 1, "no unit cell"
        tlen = int(np.frombuffer(self.buf[92:96], "<i4")[0])
        o = 92 + 4 + tlen + 4
        self.n = int(np.frombuffer(self.buf[o + 4:o + 8], "<i4")[0])
        self.start = o + 12
        self.size = 56 + 3 * (8 + 4 * self.n)
        self.nf = (len(self.buf) - self.start) // self.size

    def frame(self, k):
        o = self.start + k * self.size
        cell = np.frombuffer(self.buf[o + 4:o + 52], "<f8")
        o += 56
        xyz = np.empty((self.n, 3))
        for d in range(3):
            xyz[:, d] = np.frombuffer(self.buf[o + 4:o + 4 + 4 * self.n], "<f4")
            o += 8 + 4 * self.n
        return xyz, cell[[0, 2, 5]].copy()


def wall_force(x, lower, upper):
    return np.where(x > upper, -KWALL * (x - upper), np.where(x < lower, KWALL * (lower - x), 0.0))


def main(psf, cvin, out, lower, upper, dirs):
    m = psf_masses(psf)
    main_i, ref_i = groups(cvin)
    lines = []
    for d in map(Path, dirs):
        tr = read_traj(d / "run.colvars.traj")
        step, x = tr["step"], tr["distz"]
        # drop the duplicated first line of a continuation segment if present
        keep = np.r_[True, np.diff(step) > 0]
        step, x = step[keep], x[keep]
        fa = tr.get("fa_distz")[keep]
        ft = tr.get("ft_distz")
        ft = None if ft is None else ft[keep]
        dx = np.diff(x)
        cross = np.sum(np.sign(x[1:] - HALF) != np.sign(x[:-1] - HALF))
        r = {"run": d.parent.name + "/" + d.name, "n_steps": int(step[-1] - step[0]), "x_min": x.min(), "x_max": x.max(),
             "max_abs_dx_per_step": np.abs(dx).max(), "crossings_of_L/2": int(cross),
             "frac_time_above_L/2": float(np.mean(x > HALF))}
        lo, up = float(lower), float(upper)
        if "E_mywalls" in tr or True:
            beyond_u, beyond_l = x > up, x < lo
            r["steps_beyond_upper"] = int(beyond_u.sum())
            r["steps_beyond_lower"] = int(beyond_l.sum())
            if beyond_u.any():
                r["fa_sign_beyond_upper(max)"] = float(fa[beyond_u].max())
            if beyond_l.any():
                r["fa_sign_beyond_lower(min)"] = float(fa[beyond_l].min())
            if "abf" not in d.as_posix() and "walltest" in d.as_posix():
                r["max_abs(fa - analytic wall force)"] = float(np.abs(fa - wall_force(x, lo, up)).max())
                inside = (x >= lo) & (x <= up)
                r["max_abs_fa_inside_walls"] = float(np.abs(fa[inside]).max())
        # force continuity across L/2: means in 0.2 A on either side
        for name, f in (("fa", fa), ("ft", ft)):
            if f is None:
                continue
            left = (x > HALF - 0.2) & (x <= HALF)
            right = (x > HALF) & (x <= HALF + 0.2)
            if left.sum() > 10 and right.sum() > 10:
                sl = f[left].std() / np.sqrt(left.sum()); sr = f[right].std() / np.sqrt(right.sum())
                r[f"{name}_mean_left/right_of_L/2"] = f"{f[left].mean():.3f}/{f[right].mean():.3f} (naive se {sl:.3f}/{sr:.3f}, n {left.sum()}/{right.sum()})"
            # largest step-to-step jump in applied force between consecutive steps that cross L/2
            c = np.flatnonzero(np.sign(x[1:] - HALF) != np.sign(x[:-1] - HALF))
            if c.size:
                r[f"max_abs_d{name}_at_crossing_steps"] = float(np.abs(f[c + 1] - f[c]).max())
                r[f"median_abs_d{name}_all_steps"] = float(np.median(np.abs(np.diff(f))))
        dcd = d / "run.dcd"
        if dcd.exists():
            D = DCD(dcd)
            xs, steps = [], []
            for k in range(D.nf):
                xyz, box = D.frame(k)
                zm = np.average(xyz[main_i, 2], weights=m[main_i])
                zr = np.average(xyz[ref_i, 2], weights=m[ref_i])
                dz = zm - zr
                dz -= box[2] * np.round(dz / box[2])
                xs.append(np.mod(dz, box[2]))
                steps.append(D.istart + k * D.nsavc)  # header ISTART/NSAVC
            xs, steps = np.array(xs), np.array(steps)
            lookup = dict(zip(step.astype(int), x))
            best = None
            for off in (0, -1, 1):
                pairs = [(xs[k], lookup[s + off]) for k, s in enumerate(steps) if s + off in lookup]
                p = np.array(pairs)
                if p.size == 0:
                    continue
                dev = np.abs(p[:, 0] - p[:, 1]).max()
                if best is None or dev < best[1]:
                    best = (off, dev, len(p))
            r["dcd_frames"] = D.nf
            r["dcd_x_range"] = f"{xs.min():.3f}-{xs.max():.3f}"
            r["dcd_frames_beyond_L/2"] = int(np.sum(xs > HALF))
            r["max_abs(x_colvars - x_coords)"] = best[1]
            r["step_offset_dcd_vs_traj"] = best[0]
            r["compared_frames"] = best[2]
        lines.append(r)
        print(r, flush=True)
    keys = []
    for r in lines:
        keys += [k for k in r if k not in keys]
    with open(out, "w") as f:
        f.write("\t".join(keys) + "\n")
        for r in lines:
            f.write("\t".join(str(r.get(k, "")) for k in keys) + "\n")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6:])
