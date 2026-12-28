#!/usr/bin/env python3
"""Pack one original ABF window (text, one x value per MD step) into the format of read_packed.py.

x is the coordinate of the paper (membrane center at 0), in angstrom, one value per 2 fs step.
Encoding: q = round((x - x0) * 1024) as uint16 with x0 = floor(min(x)) - 1; int8 differences of q;
frames within 0.002 A of a multiple of 0.25 A are stored exactly (float64 as read from the text).
The script decodes its own output and checks it against the text before it reports success.
"""
import hashlib, json, sys
from pathlib import Path
import numpy as np

SCALE = 1024.0
EXACT_TOL = 0.002
src, dst = Path(sys.argv[1]), Path(sys.argv[2])
npy_out = Path(sys.argv[3]) if len(sys.argv) > 3 else None

h = hashlib.sha256()
with open(src, "rb") as f:
    for b in iter(lambda: f.read(1 << 22), b""):
        h.update(b)
x = np.loadtxt(src, dtype=np.float64)
assert x.ndim == 1 and np.isfinite(x).all()
n = x.size
x0 = float(np.floor(x.min()) - 1.0)
q = np.rint((x - x0) * SCALE).astype(np.int64)
assert q.min() >= 0 and q.max() <= 65535, (q.min(), q.max())
dq = np.diff(q)
assert np.abs(dq).max() <= 127, f"step too large for int8: {np.abs(dq).max()}"
near = np.abs(x * 4.0 - np.rint(x * 4.0)) <= 4.0 * EXACT_TOL
idx = np.flatnonzero(near).astype(np.int64)
patch = x[idx].copy()
np.savez_compressed(dst, q0=np.int32(q[0]), dq=dq.astype(np.int8), idx=idx, patch=patch,
                    x0=np.float64(x0), scale=np.float64(SCALE))
del q, dq, near

# decode exactly as read_packed.load_packed / bw_run3.decode and compare with the text
z = np.load(dst, allow_pickle=False)
qd = (int(z["q0"]) + np.concatenate([[0], np.cumsum(z["dq"], dtype=np.int64)])).astype(np.uint16)
y = float(z["x0"]) + qd.astype(np.float64) / float(z["scale"])
del qd
y[z["idx"]] = z["patch"]
assert y.size == n
err = np.abs(y - x)
max_err = float(err.max())
assert max_err <= 2.0 ** -11 + 1e-12, max_err
exact_ok = bool(np.array_equal(y[idx], x[idx]))
# every frame lies on the same side of every multiple of 0.25 A (all interval and wall boundaries)
cell_mismatch = int(np.count_nonzero(np.floor(y * 4.0) != np.floor(x * 4.0)))
on_boundary_changed = int(np.count_nonzero((y * 4.0 == np.rint(y * 4.0)) != (x * 4.0 == np.rint(x * 4.0))))
assert exact_ok and cell_mismatch == 0 and on_boundary_changed == 0
if npy_out is not None:
    np.save(npy_out, y)
hp = hashlib.sha256(dst.read_bytes()).hexdigest()
print(json.dumps({"source": src.name, "source_bytes": src.stat().st_size, "source_sha256": h.hexdigest(),
                  "packed": dst.name, "bytes": dst.stat().st_size, "sha256": hp, "frames": int(n),
                  "x_first": float(x[0]), "x_last": float(x[-1]), "x_min": float(x.min()), "x_max": float(x.max()),
                  "max_abs_step": float(np.abs(np.diff(x)).max()), "exact_frames": int(idx.size),
                  "x0": x0, "scale": SCALE, "max_abs_quantization_error": max_err,
                  "exact_frames_bit_identical": exact_ok, "cell_mismatches": cell_mismatch,
                  "boundary_coincidence_changes": on_boundary_changed}))
