# interval-paper-data: copy of the SC/6-MHO bulk-window analysis script bw_split3.py, as run for the pooled
# 0-204 ns result (first 2 ns of each replica discarded). Everything below this header is unchanged.
# Paths in the code refer to the original working folders; see bulk-window/README.md.
# [SC/6-MHO: 3-way merge of bulk-window-6mho/analysis2/bw_split2.py with the changes water analysis2 -> analysis3 (extension, 2026-12-27; water/acetone text kept as provenance), 6-MHO constants and paths.]
"""(Copy of analysis2/bw_split2.py for the EXTENDED second run, 2026-12-27: six 34 ns pieces s1..s6 at the
segment boundaries, plus two CONTIGUOUS ranges per replica, c12 = 2-102 ns (frames 1e6..51e6, the data of the
second-run analysis) and c3 = 102-204 ns (frames 51e6..102e6, the extension alone); old windows 1 and 7 cut
at the same times up to 204 ns and 204 ns..end. Output ../results3/p3/split.)

(Copy of bulk-window-6mho/analysis/bw_split.py for the second SC/acetone run.)
(Copy of bulk-window-6mho/analysis/bw_split.py for the second SC/6-MHO run (via bulk-window-acetone/analysis2).)
Time dependence of D in the new window and in the old windows.

New window: each replica split at the segment boundaries (after the 2 ns discard):
  s1 = steps 1e6..17e6, s2 = 17e6..34e6, s3 = 34e6..51e6 (each piece a separate source, so
  residence segments are cut and censored at the split). Per (replica, piece) integer sums N, S.
Old windows: each old window split into halves (first / second half of its frames).
Same grid, widths, sampling period and symmetry as rta_combined.py; no blocking SEMs.

Usage: python bw_split.py new <rNN>   -> ../results/p2/split/<rNN>.npz
       python bw_split.py old <half>  -> ../results/p2/split/old_h<half>.npz   (half = 1 or 2)
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import rta_combined as rc  # noqa: E402
from bw_run3 import NPY_OLD, decode, sums  # noqa: E402
from pdda import analyze_diffusivity  # noqa: E402
from pdda.rta import RTAWindow, WallDomain  # noqa: E402

OUT = HERE.parent / "results3" / "p3" / "split"
# s1-s3 exactly as in bw_split2.py (s3 includes frame 51e6, so the second-run pieces are reproduced bit for bit);
# s4 starts at frame 51e6 (102 ns) like the contiguous c3, so that one frame is shared by s3 and s4.
CUTS = [(1_000_000, 17_000_000), (17_000_000, 34_000_000), (34_000_000, 51_000_001),
        (51_000_000, 68_000_000), (68_000_000, 85_000_000), (85_000_000, 102_000_001)]
CONTIG = {"c12": (1_000_000, 51_000_001), "c3": (51_000_000, 102_000_001)}


class Piece:
    def __init__(self, rep, a, b, shift=None):
        self.rep, self.a, self.b, self.shift = rep, a, b, shift

    def __array__(self, dtype=None, copy=None):
        x = decode(self.rep)[self.a:self.b]
        return x if self.shift is None else x - self.shift


class OldHalf:
    def __init__(self, k, half):
        self.k, self.half = k, half

    def __array__(self, dtype=None, copy=None):
        x = np.load(NPY_OLD / f"window_{self.k:02d}.npy", mmap_mode="r")
        n = x.size // 2
        return np.array(x[:n] if self.half == 1 else x[n:], dtype=np.float64)


def run(wins):
    return analyze_diffusivity(wins, positions=rc.GRID_NEW, interval_widths=rc.WIDTHS,
                               sampling_period=rc.SAMPLING_PERIOD, symmetry_center=0.0)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    if sys.argv[1] == "new":
        rep = sys.argv[2]
        res = {}
        for s, (a, b) in list(enumerate(CUTS, 1)) + list(CONTIG.items()):
            an = run([RTAWindow([Piece(rep, a, b)], WallDomain(rc.LOWER, rc.UPPER)),
                      RTAWindow([Piece(rep, a, b, rc.BOX)], WallDomain(rc.LOWER - rc.BOX, rc.UPPER - rc.BOX))])
            N, S = sums(an)
            res[f"N{s}"], res[f"S{s}"] = N, S
            res[f"frames{s}"] = np.array(Piece(rep, a, b).__array__().size)
        np.savez_compressed(OUT / f"{rep}.npz", **res)
    elif sys.argv[1] == "oldwin":  # old window k alone, pieces 2-34, 34-68, 68-102, 102-end ns
        k = int(sys.argv[2])
        res = {}
        x = np.load(NPY_OLD / f"window_{k:02d}.npy", mmap_mode="r")
        res["frames"] = np.array(x.size)
        # 6-MHO: old windows 1 and 7 hold 80,000,001 frames (160 ns), so the cuts are clipped to the window and empty
        # pieces (170-204 ns, 204 ns-end) are skipped; piece 5 is then 136-160 ns. Frame range of each piece recorded.
        for s, (a, b) in enumerate(CUTS + [(102_000_001, x.size)], 1):
            b = min(b, x.size)
            if b - a < 2:
                continue
            an = run([RTAWindow([np.array(x[a:b], dtype=np.float64)], WallDomain(*rc.OLD_BOUNDS[k]))])
            N, S = sums(an)
            res[f"N{s}"], res[f"S{s}"] = N, S
            res[f"range{s}"] = np.array([a, b])
        np.savez_compressed(OUT / f"old{k}_pieces.npz", **res)
    else:
        half = int(sys.argv[2])
        an = run([RTAWindow([OldHalf(k, half)], WallDomain(*b)) for k, b in rc.OLD_BOUNDS.items()])
        N, S = sums(an)
        np.savez_compressed(OUT / f"old_h{half}.npz", N=N, S=S, D=an.diffusivities)
    print("done", sys.argv[1:], flush=True)


if __name__ == "__main__":
    main()
