# (SC/6-MHO: copy of water/cluster3/shrink3.py; code identical to cluster/second6mho/shrink2.py.)
"""(Copy of cluster/second6mho/shrink2.py for the second SC/water run, unchanged.) Lossless smaller copy of a compact replica file (encode2.py) for the Mac: the uint16 trajectory q is
stored as its first value q0 plus int8 step differences dq (|dq| <= 127 is checked), zlib-compressed.
Decoding: q = q0 + concatenate([0], cumsum(dq)). The script decodes the result and checks that q, idx and
patch are identical to the input, so the reconstructed x' is bit-identical.
Usage: python shrink2.py <compact .npz> <out .npz>
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

src, dst = sys.argv[1], sys.argv[2]
z = np.load(src)
q = z["q"].astype(np.int32)
d = np.diff(q)
assert np.abs(d).max() <= 127, np.abs(d).max()
np.savez_compressed(dst, q0=np.array(q[0], np.int32), dq=d.astype(np.int8), idx=z["idx"], patch=z["patch"],
                    x0=z["x0"], scale=z["scale"])
y = np.load(dst)
q2 = (int(y["q0"]) + np.concatenate(([0], np.cumsum(y["dq"], dtype=np.int64)))).astype(np.uint16)
ok = bool(np.array_equal(q2, z["q"]) and np.array_equal(y["idx"], z["idx"]) and np.array_equal(y["patch"], z["patch"])
          and float(y["x0"]) == float(z["x0"]) and float(y["scale"]) == float(z["scale"]))
info = {"src": src, "src_md5": hashlib.md5(Path(src).read_bytes()).hexdigest(), "dst_bytes": Path(dst).stat().st_size,
        "max_abs_dq": int(np.abs(d).max()), "identical": ok}
Path(dst.replace(".npz", "_shrink.json")).write_text(json.dumps(info) + "\n")
print(json.dumps(info), flush=True)
sys.exit(0 if ok else 1)
