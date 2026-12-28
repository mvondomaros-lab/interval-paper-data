"""Write NAMD/Colvars templates for the SC/6-MHO bulk window across the periodic boundary.

The 6-MHO ABF NAMD config is not published; md.namd is the published SC/water abf.conf
(interval-paper-data/SC/water/abf.conf) with the cluster's GPU-resident adaptations used in
the unbiased MD runs. Colvars groups are the published 6-MHO ABF
lists (interval-paper-data/SC/6mho/colvars.in), checked against the mem_6mho PSF
(tables/atom_groups.txt).

Colvar: x = distanceZ(main = 6-MHO COM, ref = membrane heavy-atom COM), minimum image
(Colvars default), made periodic with period = L_z and wrapAround = L_z/2, so x lies in
[0, L_z) and is continuous through L_z/2 = 47.5719 A (the periodic boundary of the old frame).

Usage: python make_templates.py <out dir>
Writes <out>/templates/{md.namd, colvars_prod.in, colvars_walltest.in}
"""
import re
import sys
from pathlib import Path

BOX_C = 95.143797           # mem_6mho box c (nvt3 Config/box.xsc and all restart .xsc; NVT)
HALF = BOX_C / 2            # 47.5718985
LOWER_WALL = 32.0
UPPER_WALL = BOX_C - LOWER_WALL   # 63.143797, symmetric about HALF
# ABF grid: width 0.1 A as in production; 312 bins centred on HALF (to 0.002 A),
# reaching 0.03 A beyond each wall. (31.14379 A between walls is not a multiple of 0.1.)
GRID_LOWER, GRID_UPPER = 31.97, 63.17
ROOT = "/home/domaros/Projects/binsize-revision1-bulkwindow"
PUBLISHED = Path.home() / "Projects/interval-paper-data/SC/6mho/colvars.in"

text = PUBLISHED.read_text()
MAIN = " ".join(re.search(r"main\s*\{\s*atomNumbers\s*\{([^}]*)\}", text).group(1).split())
REF = re.search(r"ref\s*\{\s*atomNumbers\s*\{([^}]*)\}", text).group(1).split()
REF = "\n        ".join(" ".join(REF[i:i + 20]) for i in range(0, len(REF), 20))

COLVAR = f"""colvar {{
  name distz
  outputTotalForce on
  outputAppliedForce on
  width 0.1
  lowerBoundary {GRID_LOWER}
  upperBoundary {GRID_UPPER}
  distanceZ {{
    period {BOX_C}
    wrapAround {HALF:.7f}
    main {{
      atomNumbers {{ {MAIN} }}
    }}
    ref {{
      atomNumbers {{
        {REF}
      }}
    }}
  }}
}}
"""


def colvars(lower, upper, abf, restart_freq):
    out = f"colvarsTrajFrequency    1\ncolvarsRestartFrequency {restart_freq}\n\n{COLVAR}\n"
    out += f"""harmonicWalls {{
  name mywalls
  colvars distz
  lowerWalls {lower}
  upperWalls {upper}
  lowerWallConstant 5.0
  upperWallConstant 5.0
  outputEnergy on
}}
"""
    if abf:
        out += """
abf {
  name     SPP6MO_bulk_abf
  colvars  distz
  fullSamples 1000
  updateBias yes
}
"""
    return out


MD = f"""# SC/6-MHO bulk-window ABF segment. Filled in by fill.sh.
# Physics as in the published SC ABF runs (interval-paper-data SC/water/abf.conf);
# GPU-resident NAMD 3.0.3 (no stepspercycle/pairlistsPerCycle).
structure          {ROOT}/inputs/structure.psf
coordinates        {ROOT}/inputs/coordinates.pdb
binCoordinates     @COOR@
extendedSystem     @XSC@
temperature        305.15
seed               @SEED@
firsttimestep      @FIRST@
parameters         {ROOT}/inputs/parameters.prm
paraTypeCharmm     on
exclude            scaled1-4
1-4scaling         1.0
cutoff             12.0
switching          on
vdwForceSwitching  on
switchdist         10.0
pairlistdist       16.0
PME                yes
PMEInterpOrder     6
PMEGridSpacing     1.0
timestep           2.0
rigidBonds         all
nonbondedFreq      1
fullElectFrequency 2
stochRescale       on
stochRescaleTemp   305.15
stochRescalePeriod 1.0
stochRescaleHeat   yes
wrapWater          off
wrapAll            off
GPUresident        on
outputName         run
binaryOutput       yes
restartfreq        500000
dcdfreq            @DCDFREQ@
dcdUnitCell        yes
xstFreq            50000
outputEnergies     @EFREQ@
outputTiming       50000
colvars            on
colvarsConfig      colvars.in
@COLVARSINPUT@
run                @NSTEPS@
"""

if __name__ == "__main__":
    out = Path(sys.argv[1]) / "templates"
    out.mkdir(parents=True, exist_ok=True)
    (out / "md.namd").write_text(MD)
    (out / "colvars_prod.in").write_text(colvars(LOWER_WALL, f"{UPPER_WALL:.6f}", True, 500000))
    # wall test: narrow walls symmetric about the boundary, no ABF (applied force = wall force)
    (out / "colvars_walltest.in").write_text(colvars(44.0, f"{BOX_C - 44.0:.6f}", False, 0))
    print("walls", LOWER_WALL, UPPER_WALL, "grid", GRID_LOWER, GRID_UPPER, "bins", round((GRID_UPPER - GRID_LOWER) / 0.1, 6))
