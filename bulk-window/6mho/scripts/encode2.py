"""(Copy of acetone/cluster/encode2.py for the second SC/6-MHO run; unchanged except this line. BOX equal.)
Compact, estimator-exact copy of one packed replica (x' float64, every 2 fs) for the Mac.

RTA in PDDA uses a trajectory only through the state index searchsorted(boundaries, y, 'right')
of the transformed coordinate y, with boundaries c +- L/2 of the analysis grid. All boundaries used
here lie on three lattices in the x' frame: 0.25 k (window B and its reflection), BOX + 0.25 k
(window A = x' - BOX and its reflection) and BOX - 0.25 k (new window reflected about L_z/2).

Encoding: q = round((x' - 30) * 1024) as uint16 (step 2^-10 A, error <= 4.9e-4 A), plus the exact
float64 x' at every frame within MARGIN = 2e-3 A of any lattice point (patch). Reconstruction
x = 30 + q / 1024; x[idx] = patch. Away from the patched frames the reconstruction is more than
1.5e-3 A from every boundary, so every state is unchanged. This is verified here for the actual
boundary sets and transformations of rta_combined.py (combined/per-replica grid and newonly grid).

Usage: python encode.py <packed .npy> <out .npz>
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

BOX = 95.143797
X0, SCALE, MARGIN = 30.0, 1024.0, 2e-3
WIDTHS = np.arange(0.5, 15.0 + 0.5, 0.5)
GRID_NEW = np.arange(-47.5, 47.5 + 0.25, 0.5)
ABS_C = np.arange(32.5, 47.5 + 0.25, 0.5)


def boundaries(centers):
    lower = centers[None, :] - WIDTHS[:, None] / 2.0
    upper = centers[None, :] + WIDTHS[:, None] / 2.0
    return np.unique(np.concatenate((lower.ravel(), upper.ravel())))


def decode(q, idx, patch):
    x = X0 + q.astype(np.float64) / SCALE
    x[idx] = patch
    return x


def lattice_distance(x, offset):
    y = (x - offset) / 0.25
    return np.abs(y - np.round(y)) * 0.25


def main(src, dst):
    info = encode(np.load(src), src, dst)
    if not info["ok"]:
        sys.exit(1)


def encode(x, src, dst):
    assert x.dtype == np.float64 and x.ndim == 1
    q = np.round((x - X0) * SCALE)
    assert q.min() >= 0 and q.max() <= 65535
    q = q.astype(np.uint16)
    near = np.zeros(x.size, bool)
    for off in (0.0, BOX):
        near |= lattice_distance(x, off) < MARGIN
    near |= lattice_distance(BOX - x, 0.0) < MARGIN
    idx = np.flatnonzero(near).astype(np.int64)
    patch = x[idx].copy()
    xr = decode(q, idx, patch)
    max_err = float(np.abs(xr - x).max())
    checks = {}
    b_comb, b_new = boundaries(GRID_NEW), boundaries(ABS_C)
    transforms = {
        "comb_B": (b_comb, lambda v: v), "comb_B_refl": (b_comb, lambda v: 2.0 * 0.0 - v),
        "comb_A": (b_comb, lambda v: v - BOX), "comb_A_refl": (b_comb, lambda v: 2.0 * 0.0 - (v - BOX)),
        "newonly": (b_new, lambda v: v), "newonly_refl": (b_new, lambda v: 2.0 * (BOX / 2) - v),
    }
    chunk = 5_000_000
    for name, (b, f) in transforms.items():
        bad = 0
        for i in range(0, x.size, chunk):
            s0 = np.searchsorted(b, f(x[i:i + chunk]), side="right")
            s1 = np.searchsorted(b, f(xr[i:i + chunk]), side="right")
            bad += int(np.sum(s0 != s1))
        checks[name] = bad
    ok = all(v == 0 for v in checks.values())
    info = {"src": str(src), "src_md5": hashlib.md5(Path(src).read_bytes()).hexdigest(), "frames": int(x.size),
            "patched": int(idx.size), "patched_fraction": idx.size / x.size, "max_abs_reconstruction_error": max_err,
            "state_mismatches": checks, "ok": ok}
    np.savez(dst, q=q, idx=idx, patch=patch, x0=X0, scale=SCALE)
    Path(str(dst).replace(".npz", "_encode.json")).write_text(json.dumps(info, indent=1) + "\n")
    return info


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
