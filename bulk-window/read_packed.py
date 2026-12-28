#!/usr/bin/env python3
"""Read one packed bulk-window replica file (sc_<system>_bulk_r<NN>.npz) into x(t).

Requirements: Python >= 3.9 and NumPy. No other package is needed.

What the file holds
-------------------
One replica of a bulk-window ABF simulation of SC/water, SC/acetone, or SC/6-MHO:
the Colvars variable ``distz`` (here called x') at every MD step from step 0 to
step 102,000,000, that is, 102,000,001 frames spaced by 2 fs (0.002 ps), or
0 to 204 ns. Frame k belongs to MD step k and time t = 0.002 k ps.

x' is in angstrom. It is the z component of the vector from the center of mass
of the membrane heavy atoms to the center of mass of the permeant, at the
nearest periodic image, wrapped into [0, L_z) (Colvars ``period`` L_z and
``wrapAround`` L_z/2). The simulations confine x' to the water phase between
harmonic walls at 32.0 Å and L_z - 32.0 Å, so x' runs continuously through
L_z/2, the middle of the water slab. The coordinate x of the paper (membrane
center at 0) is x' where x' <= L_z/2 and x' - L_z where x' > L_z/2. L_z is
95.143997 Å for SC/water and 95.143797 Å for SC/acetone and SC/6-MHO.

Encoding (written by encode2.py, then made smaller by shrink3.py; both are in
<system>/scripts/)
--------------------------------------------------------------------------
The .npz archive (zlib-compressed, ``numpy.savez_compressed``) contains

    q0     int32 scalar   quantized value of frame 0
    dq     int8 array     q[k+1] - q[k] for k = 0 .. N-2 (|dq| <= 127)
    idx    int64 array    indices of frames stored exactly
    patch  float64 array  exact x' at those frames
    x0     float64 scalar offset, 30.0 Å
    scale  float64 scalar 1024.0 per Å

Decoding, exactly as in the analysis (``decode`` in analysis/<system>/bw_run3.py):

    q = (q0 + concatenate([0], cumsum(dq))).astype(uint16)
    x = x0 + q.astype(float64) / scale
    x[idx] = patch

Precision of the stored values
------------------------------
The packed trajectory was built from the Colvars trajectory files
(run.colvars.traj, text with 15 significant digits, ``%.14e``). The value of x'
read from that text as float64 is the reference below.

* Frames listed in ``idx`` (about 3 % of all frames) are stored exactly: they
  are bit-identical to the float64 value read from the Colvars text. These are
  all frames within 0.002 Å of a multiple of 0.25 Å in x', in x' - L_z, or in
  L_z - x', i.e. near every interval boundary c +- L/2 used by the analysis
  (0.5 Å position grid, widths 0.5-15 Å in steps of 0.5 Å).
* All other frames are rounded to the nearest multiple of 2**-10 Å
  (0.0009765625 Å). Their error is at most 2**-11 Å = 0.00049 Å; the largest
  error recorded per replica by encode2.py is 0.000488281 Å.
* Consequence: in the residence-time analysis, every frame falls into the same
  interval state as with the exact values. encode2.py checked this for all six
  boundary sets and coordinate transformations of the analysis and found zero
  mismatches in every replica. The RTA results computed from these files are
  therefore identical to those from the full-precision trajectory, but the
  files are not a lossless copy of the Colvars trajectory.
* shrink3.py (int8 differences of q plus zlib) is lossless with respect to the
  encode2.py output; it decoded its own output and found q, idx, and patch
  identical for every replica.

The analysis discards the first 2 ns of every replica (frames 0..999,999) and
uses frames 1,000,000..102,000,000.

Usage
-----
    python read_packed.py FILE.npz --info
    python read_packed.py FILE.npz --out x.npy
    python read_packed.py FILE.npz --slice 1000000::500 --out x_every_ps.npy

In Python:

    from read_packed import load_packed
    x = load_packed("sc_water_bulk_r01.npz")         # float64, 102,000,001 values
    t_ps = 0.002 * np.arange(x.size)

The full array takes 0.82 GB; decoding needs about twice that at its peak.

Original ABF windows
--------------------
The files sc_<system>_window_<NN>.npz (see ../original-windows/README.md) use
the same arrays and are read by the same functions. They hold x, the coordinate
of the paper, instead of x'; their length and offset x0 differ from file to
file, and the analysis uses all of their frames.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

SAMPLING_PERIOD_PS = 0.002          # one frame per MD step of 2 fs
DISCARD_FRAMES = 1_000_000          # first 2 ns, dropped by the analysis
CHUNK = 5_000_000                   # frames decoded at a time


def _open(path):
    z = np.load(path, allow_pickle=False)
    expected = {"q0", "dq", "idx", "patch", "x0", "scale"}
    if set(z.files) != expected:
        raise ValueError(f"{path}: unexpected arrays {sorted(z.files)}, expected {sorted(expected)}")
    return z


def load_packed(path, start=None, stop=None, step=None):
    """Return x' (Å, float64) of one replica, optionally sliced as x[start:stop:step].

    The values are bit-identical to those of the analysis loader
    (bw_run3.decode). The integer sequence q is rebuilt in chunks with exact
    int64 arithmetic, and x = x0 + q / scale is evaluated elementwise with the
    same float64 operations, so chunking does not change any value.
    """
    z = _open(path)
    q0 = int(z["q0"])
    dq = z["dq"]
    x0 = float(z["x0"])
    scale = float(z["scale"])
    idx = z["idx"]
    patch = z["patch"]
    n = dq.size + 1

    x = np.empty(n, dtype=np.float64)
    carry = q0                                   # q of the frame before the chunk
    x[0] = x0 + np.float64(np.uint16(q0)) / scale
    for i in range(0, dq.size, CHUNK):
        d = dq[i:i + CHUNK]
        q = carry + np.cumsum(d, dtype=np.int64)  # q of frames i+1 .. i+len(d)
        carry = int(q[-1])
        if q.min() < 0 or q.max() > 65535:
            raise ValueError(f"{path}: quantized value outside uint16 range")
        x[i + 1:i + 1 + d.size] = x0 + q.astype(np.uint16).astype(np.float64) / scale
    x[idx] = patch
    if start is None and stop is None and step is None:
        return x
    return x[slice(start, stop, step)].copy()


def info(path):
    """Summary of one file: frames, time span, first/last/min/max x', encoding counts, sha256."""
    p = Path(path)
    z = _open(p)
    x = load_packed(p)
    used = x if "_window_" in p.name else x[DISCARD_FRAMES:]   # original windows: all frames are used
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return {
        "file": p.name,
        "bytes": p.stat().st_size,
        "sha256": h.hexdigest(),
        "frames": int(x.size),
        "sampling_period_ps": SAMPLING_PERIOD_PS,
        "t_first_ns": 0.0,
        "t_last_ns": (x.size - 1) * SAMPLING_PERIOD_PS / 1000.0,
        "x_first": float(x[0]),
        "x_last": float(x[-1]),
        "x_min": float(x.min()),
        "x_max": float(x.max()),
        "max_abs_step": float(np.abs(np.diff(used)).max()),
        "frames_used_by_analysis": int(used.size),
        "exact_frames": int(z["idx"].size),
        "x0": float(z["x0"]),
        "scale": float(z["scale"]),
    }


def _parse_slice(text):
    parts = text.split(":")
    if len(parts) > 3:
        raise argparse.ArgumentTypeError("slice must be start:stop[:step]")
    vals = [int(v) if v.strip() else None for v in parts] + [None] * (3 - len(parts))
    return tuple(vals)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("file", help="packed replica file (.npz)")
    ap.add_argument("--info", action="store_true", help="print a JSON summary of the file")
    ap.add_argument("--out", help="write x' (after --slice) to this .npy file")
    ap.add_argument("--slice", type=_parse_slice, default=(None, None, None), metavar="START:STOP[:STEP]",
                    help="frames to keep, Python slice syntax on frame indices (frame k = step k = 0.002 k ps)")
    a = ap.parse_args(argv)
    if not a.info and not a.out:
        ap.error("give --info and/or --out")
    if a.info:
        print(json.dumps(info(a.file), indent=1))
    if a.out:
        x = load_packed(a.file, *a.slice)
        np.save(a.out, x)
        print(f"wrote {x.size} frames to {a.out}", file=sys.stderr)


if __name__ == "__main__":
    main()
