"""check_coor.py <run.coor> <run.xsc>: print max |coordinate| in box lengths; exit 1 if > 60."""
import sys
import numpy as np
raw = open(sys.argv[1], "rb").read()
n = np.frombuffer(raw[:4], "<i4")[0]
xyz = np.frombuffer(raw[4:4 + 24 * n], "<f8").reshape(n, 3)
v = [l for l in open(sys.argv[2]) if l.strip() and not l.startswith("#")][-1].split()
box = np.array([float(v[1]), float(v[5]), float(v[9])])
m = float(np.max(np.abs(xyz) / box))
print(f"max_box_lengths={m:.2f}")
sys.exit(0 if np.isfinite(m) and m < 60 else 1)
