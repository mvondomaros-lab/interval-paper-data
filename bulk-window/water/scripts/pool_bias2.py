"""pool_bias2.py <first-run OUT> <replica tsv> <pool dir> <start dir> <abf name> <segments> <nsteps>

Second bulk-window run: every replica's segment 1 starts from the
SUM of the ABF samples of all first-run replicas at the end of their last segment, and from the
coordinates and box of the end of the same first-run replica.

Refuses (exit 1, writes nothing) unless every replica in <replica tsv> has
<OUT>/<rep>/seg<segments>/DONE and an end state at step segments*nsteps.

Pooling: n(b) = sum_i n_i(b); g(b) = sum_i n_i(b) g_i(b) / n(b) (Colvars stores the mean
gradient in .grad and in the state file and multiplies it by the count on reading).
Checks: all replicas share the grid of the .count/.grad headers; each state file's samples and
gradient equal the replica's run.count/run.grad.

Writes (refuses to overwrite an existing pool dir or start file):
  <pool>/<rep>.colvars.state  pooled ABF state for replica <rep>: step 0, colvar x = <rep>'s own end
                              value, samples = n, gradient = g (otherwise the replica's own state text)
  <pool>/pooled.count, pooled.grad   the same pooled grid in Colvars' multicol format
  <pool>/pool_summary.json           inputs with md5, statistics
  <pool>/POOLED_OK                   written last
  <start>/<rep>.coor, <rep>.xsc      copies of <OUT>/<rep>/seg<segments>/run.coor, run.xsc
"""
import hashlib
import json
import re
import shutil
import sys
from pathlib import Path

import numpy as np

out, tsv, pool, starts, abf_name = map(str, sys.argv[1:6])
SEG, NSTEPS = int(sys.argv[6]), int(sys.argv[7])
OUT, POOL, STARTS = Path(out), Path(pool), Path(starts)
END = SEG * NSTEPS


def die(msg):
    print(f"ERROR pool_bias2: {msg}", file=sys.stderr)
    sys.exit(1)


def md5(p):
    return hashlib.md5(Path(p).read_bytes()).hexdigest()


def read_multicol(p):
    lines = Path(p).read_text().splitlines()
    head = lines[1].split()[1:]
    lower, width, nbins = float(head[0]), float(head[1]), int(head[2])
    rows = np.array([l.split() for l in lines if l.strip() and not l.startswith("#")], float)
    if rows.shape != (nbins, 2):
        die(f"{p}: {rows.shape} rows, expected ({nbins}, 2)")
    return (lower, width, nbins), rows[:, 0], rows[:, 1]


def parse_state(p, nbins):
    text = Path(p).read_text()
    m = re.search(r"\nabf \{\n  configuration \{\n    step (\d+)\n    name (\S+)\n  \}\n\nsamples\n"
                  r"(.*?)\n\ngradient\n(.*?)\n\}\n", text, re.S)
    if not m:
        die(f"{p}: abf block not recognised")
    step, name = int(m.group(1)), m.group(2)
    n = np.array(m.group(3).split(), float)
    g = np.array(m.group(4).split(), float)
    x = float(re.search(r"\ncolvar \{\n  name distz\n  x\s+(\S+)\n\}", text).group(1))
    top = int(re.search(r"^configuration \{\n  step\s+(\d+)", text).group(1))
    if len(n) != nbins or len(g) != nbins:
        die(f"{p}: {len(n)} samples, {len(g)} gradients, expected {nbins}")
    return text, m, top, step, name, x, n, g


def block(values, fmt, per_line):
    s = [" " + " ".join(fmt(v) for v in values[i:i + per_line]) for i in range(0, len(values), per_line)]
    return "\n".join(s)


reps = [l.split("\t")[0] for l in Path(tsv).read_text().splitlines()[1:] if l.strip()]
if len(reps) != 16:
    die(f"{tsv}: {len(reps)} replicas, expected 16")
missing = [r for r in reps if not (OUT / r / f"seg{SEG:03d}" / "DONE").is_file()]
if missing:
    die(f"no seg{SEG:03d}/DONE for {' '.join(missing)}; first run not finished, nothing written")
if POOL.exists():
    die(f"{POOL} exists; refusing to overwrite")
for r in reps:
    for ext in ("coor", "xsc"):
        if (STARTS / f"{r}.{ext}").exists():
            die(f"{STARTS}/{r}.{ext} exists; refusing to overwrite")

grid = None
per = {}
for r in reps:
    d = OUT / r / f"seg{SEG:03d}"
    gc, xc, nc = read_multicol(d / "run.count")
    gg, xg, gr = read_multicol(d / "run.grad")
    if grid is None:
        grid, centres = gc, xc
    if gc != grid or gg != grid or not np.array_equal(xc, centres) or not np.array_equal(xg, centres):
        die(f"{r}: grid {gc}/{gg} differs from {grid}")
    text, m, top, step, name, x, n, g = parse_state(d / "run.colvars.state", grid[2])
    if top != END or step != END:
        die(f"{r}: state at step {top}/{step}, expected {END}")
    if name != abf_name:
        die(f"{r}: abf name {name}, expected {abf_name}")
    if not np.array_equal(n, nc):
        die(f"{r}: state samples differ from run.count")
    if np.max(np.abs(g - gr)) > 1e-9 * max(1.0, np.max(np.abs(g))):
        die(f"{r}: state gradient differs from run.grad by {np.max(np.abs(g - gr)):.3g}")
    per[r] = dict(text=text, m=m, x=x, n=n, g=g, dir=d)

N = np.sum([per[r]["n"] for r in reps], axis=0)
G = np.divide(np.sum([per[r]["n"] * per[r]["g"] for r in reps], axis=0), N,
              out=np.zeros_like(N), where=N > 0)

POOL.mkdir(parents=True)
STARTS.mkdir(parents=True, exist_ok=True)
samples_txt = block(N, lambda v: f"{int(v)}", 8)
grad_txt = block(G, lambda v: f"{v:.17g}", 8)
for r in reps:
    t, m = per[r]["text"], per[r]["m"]
    new = (t[:m.start(3)] + samples_txt + t[m.end(3):m.start(4)] + grad_txt + t[m.end(4):])
    new = re.sub(r"(\n *step\s+)\d+", lambda mm: mm.group(1) + "0", new)
    (POOL / f"{r}.colvars.state").write_text(new)
    for ext in ("coor", "xsc"):
        shutil.copy2(per[r]["dir"] / f"run.{ext}", STARTS / f"{r}.{ext}")
        if md5(per[r]["dir"] / f"run.{ext}") != md5(STARTS / f"{r}.{ext}"):
            die(f"copy of {r}.{ext} differs")

lower, width, nbins = grid
hdr = f"# 1\n# {lower:21.14e} {width:21.14e} {nbins:10d}  0\n\n"
(POOL / "pooled.count").write_text(hdr + "".join(f"{c:21.14e} {int(v):22d}\n" for c, v in zip(centres, N)))
(POOL / "pooled.grad").write_text(hdr + "".join(f"{c:21.14e} {v:22.14e}\n" for c, v in zip(centres, G)))


def stats(n, g):
    return dict(count_min=int(n.min()), count_median=float(np.median(n)), count_max=int(n.max()),
                count_sum=int(n.sum()), grad_rms=float(np.sqrt(np.mean(g ** 2))),
                grad_rms_wrt_pooled=float(np.sqrt(np.mean((g - G) ** 2))))


summary = dict(
    first_run_out=str(OUT), segment=SEG, end_step=END, abf=abf_name,
    grid=dict(lower=lower, width=width, nbins=nbins),
    pooled=stats(N, G),
    replicas={r: dict(x_end=per[r]["x"], **stats(per[r]["n"], per[r]["g"]),
                      state_md5=md5(per[r]["dir"] / "run.colvars.state"),
                      coor_md5=md5(per[r]["dir"] / "run.coor"), xsc_md5=md5(per[r]["dir"] / "run.xsc"),
                      pooled_state_md5=md5(POOL / f"{r}.colvars.state")) for r in reps},
)
(POOL / "pool_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
(POOL / "POOLED_OK").write_text(f"{len(reps)} replicas pooled from {OUT} seg{SEG:03d}\n")
p = summary["pooled"]
print(f"pooled {len(reps)} replicas: counts min/median/max {p['count_min']}/{p['count_median']:.0f}/"
      f"{p['count_max']}, sum {p['count_sum']}, grad rms {p['grad_rms']:.4f}")
for r in reps:
    s = summary["replicas"][r]
    print(f"  {r}: x_end {s['x_end']:.3f} counts {s['count_min']}/{s['count_median']:.0f}/{s['count_max']}"
          f" grad rms {s['grad_rms']:.4f} rms(g_i - g) {s['grad_rms_wrt_pooled']:.4f}")
