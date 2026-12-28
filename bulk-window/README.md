# Bulk-window ABF simulations of the SC systems

Inputs, starting structures, starting bias, run scripts, analysis scripts, and
checksums for the bulk-window simulations of SC/water, SC/acetone, and SC/6-MHO.
In these simulations the permeant is confined to the water phase between the
membranes. They extend the residence-time analysis (RTA) of local diffusivity
to wide intervals (up to L = 15 Å) in bulk water. The position trajectories
themselves are attached to a GitHub release of this repository (see
[Data files](#data-files)).

## Simulations

**Systems.** The systems are those of [`../SC/water/`](../SC/water/),
[`../SC/acetone/`](../SC/acetone/), and [`../SC/6mho/`](../SC/6mho/): 200 SC
lipids, 4,800 water molecules, and one permeant (the tagged water, acetone, or
6-MHO). The runs used the following periodic cells (NVT, constant box):

| System | Atoms | Box / Å |
| --- | ---: | --- |
| SC/water | 32,940 | 57.146999 × 57.1476999 × 95.143997 |
| SC/acetone | 32,950 | 57.1471059 × 57.1471059 × 95.143797 |
| SC/6-MHO | 32,963 | 57.1471059 × 57.1471059 × 95.143797 |

The box of every run is in `<system>/starts/rNN.xsc`. For SC/acetone it differs
from `../SC/acetone/box.xsc` (95.359 Å along z).

**Collective variable.** x′ is the Colvars `distanceZ` variable of
`colvars.in`: the z component of the vector from the center of mass of all
lipid heavy atoms (ref, 6,692 atoms) to the center of mass of the permeant
(main), at the nearest periodic image. Unlike the original windows, it is
periodic (`period` L_z, `wrapAround` L_z/2), so x′ lies in [0, L_z) and is
continuous through L_z/2, the middle of the water slab. The atom groups are
those of `../SC/<system>/colvars.in`. In the frame of the paper (membrane
center at 0), x = x′ for x′ ≤ L_z/2 and x = x′ − L_z for x′ > L_z/2.

**Window and walls.** Harmonic walls at x′ = 32.0 Å and x′ = L_z − 32.0 Å
(63.143997 Å for water, 63.143797 Å for acetone and 6-MHO), with
`WallConstant 5.0` and a colvar width of 0.1 Å, that is,
500 kcal mol⁻¹ Å⁻². The window therefore covers 32.0 ≤ |x| ≤ L_z/2 on both
sides of the water slab.

**ABF.** One ABF bias on x′ with bins of 0.1 Å from 31.97 to 63.17 Å (312
bins) and `fullSamples 1000`. Colvars writes x′ at every step
(`colvarsTrajFrequency 1`, 2 fs).

**MD settings** (`<system>/abf.conf`): NAMD 3.0.3 in GPU-resident mode
(multicore-CUDA build) with Colvars 2024-06-04 (patch 3). They are the
settings of `../SC/water/abf.conf`:

- 2 fs time step with all bonds to hydrogen rigid;
- 12 Å cutoff with force switching from 10 Å;
- PME with order 6 and 1 Å grid spacing, evaluated every 2 steps;
- stochastic velocity rescaling at 305.15 K (period 1 ps);
- NVT.

Coordinates were written to DCD files every 50,000 steps; those files are not
included here.

**Starting bias.** Every replica started from the same pooled ABF bias:

- An earlier run of the same 16 replicas, with the bias built from zero
  (3 × 34 ns per replica), is not used for the published results and is not
  deposited.
- The pooled bias combines the ABF samples and gradients of all 16 replicas of
  that earlier run at its end (102 ns per replica), with gradients weighted by
  sample counts (`scripts/pool_bias2.py`).
- `pooled_bias/rNN.colvars.state` is the Colvars state that replica rNN loaded
  at step 0. It holds the pooled samples and gradient and the replica's own
  value of x′.
- `pooled.count` and `pooled.grad` contain the same grid in Colvars' multicolumn
  format.
- `pool_summary.json` lists statistics and checksums of the pooled inputs.
- After step 0, each replica updates its own bias.

**Starting structures.** `starts/rNN.coor` and `starts/rNN.xsc` (NAMD binary
coordinates and cell) are the final structures of replica rNN in the earlier
run. Its replicas had started from the final structures of 16 independent
restrained simulations with the permeant held at different positions in the
water phase. `scripts/prod2_replicas.tsv` maps the replicas to those
simulations.

**Replicas, segments, and chaining.**

- 16 replicas per system, each run as 6 segments of 17,000,000 steps (34 ns),
  for 102,000,000 steps or 204 ns per replica.
- Segment 1 reads `starts/rNN.coor`, `starts/rNN.xsc`, and
  `pooled_bias/rNN.colvars.state`.
- Segment s > 1 reads `run.coor`, `run.xsc`, and `run.colvars.state` of segment
  s − 1 of the same replica and continues the step count
  (`firsttimestep` = (s − 1) × 17,000,000).
- Velocities are not carried over: at the start of every segment, NAMD draws
  new velocities at 305.15 K (`temperature 305.15`, no `binVelocities`) with the
  seed listed in `segments.tsv`.
- Segments 1–3 (0–102 ns) and segments 4–6 (102–204 ns) were run as two
  submissions of the same scripts; the second set `SEGMENTS=6`.

**Run scripts** (`<system>/scripts/`, copies from the cluster; internal remarks were
removed from comments):

| File | Purpose |
| --- | --- |
| `array2.sbatch` | Slurm array: 4 tasks, each running 4 replicas on one GPU (CUDA MPS, 1 core per replica) |
| `run_task2.sh` | Runs the segments of the replicas of one task, chains them, checks each one, and writes a `DONE` record; segments with `DONE` are skipped, so a later submission with `SEGMENTS=6` extends the replicas |
| `fill2.sh` | Fills the placeholders `@COOR@`, `@XSC@`, `@SEED@`, `@FIRST@`, `@NSTEPS@`, `@DCDFREQ@`, `@EFREQ@`, and `@COLVARSINPUT@` of the configuration template |
| `prod2_replicas.tsv` | Replica list and origin of each starting structure |
| `pool_bias2.py`, `pool2.sbatch` | Build the pooled starting bias and the starting structures from the earlier run |
| `make_templates.py` | Writes the configuration template and `colvars.in` |
| `check_coor.py` | Sanity check of the coordinates after each segment |
| `check_pack3.py`, `check_pack3.sbatch`, `test_analysis.py` | Technical checks of all segments and assembly of x′(t) per replica |
| `encode2.py`, `shrink3.py`, `shrink3.sbatch` | Encoding of x′(t) into the files of the release (see [File format](#file-format)) |

The scripts contain absolute paths of the cluster on which the simulations ran
(MaRC3a, Philipps-Universität Marburg) and its Slurm account and module
setup. To run elsewhere, adapt these paths:

- `abf.conf` reads `structure.psf`, `coordinates.pdb`, and `parameters.prm`
  from a cluster `inputs/` folder.
- `structure.psf` and `parameters.prm` can be replaced by
  `../SC/<system>/structure.psf` and `../SC/<system>/parameters.prm`.
  `parameters.prm` is byte-identical in all three systems. The PSF is
  byte-identical for water and 6-MHO; for acetone it has the same content in a
  different column format.
- Any PDB of the system serves as `coordinates.pdb`, because `binCoordinates`
  replaces its positions; `../SC/<system>/coordinates.pdb` has the same atoms
  in the same order.
- On the cluster, `abf.conf` and `colvars.in` were `templates2/md.namd` and
  `templates2/colvars_prod.in`; `fill2.sh` expects these names.
- `run_task2.sh` also requires a marker file `POOLED_OK` in the bias folder,
  which `pool_bias2.py` writes.

## Data files

The 48 packed trajectories are assets of the GitHub release
[`TAG`](https://github.com/mvondomaros-lab/interval-paper-data/releases/tag/TAG)
of this repository:

```
sc_<system>_bulk_r<NN>.npz    system = water, acetone, 6mho; NN = 01–16
```

Together they take 2.53 GB (47–60 MB per file). [`SHA256SUMS`](SHA256SUMS) lists
their SHA-256 checksums. To verify a download, run `sha256sum -c SHA256SUMS`
(Linux) or `shasum -a 256 -c SHA256SUMS` (macOS) in the download folder. For
every file, [`manifest.tsv`](manifest.tsv) lists:

- release name, system, replica, size, and checksum;
- number of frames, first and last step, and time span;
- first, last, minimum, and maximum x′;
- number of exactly stored frames and the largest quantization error.

## File format

Each file holds x′ of one replica at every MD step from step 0 to step
102,000,000: 102,000,001 frames spaced by 2 fs (0.002 ps), covering 0–204 ns.
Frame k belongs to step k and time t = 0.002 k ps. Values are in Å.

The file is a compressed NumPy archive with six arrays:

| Array | Type | Content |
| --- | --- | --- |
| `q0` | int32 scalar | quantized value of frame 0 |
| `dq` | int8 | differences q[k+1] − q[k] |
| `idx` | int64 | indices of frames stored exactly |
| `patch` | float64 | x′ at those frames |
| `x0` | float64 scalar | 30.0 Å |
| `scale` | float64 scalar | 1024 Å⁻¹ |

and decodes as

```
q = (q0 + concatenate([0], cumsum(dq))).astype(uint16)
x = x0 + q / scale
x[idx] = patch
```

**Precision.** The reference is the value of x′ in the Colvars trajectory
(text with 15 significant digits), read as float64.

- About 3 % of the frames are stored exactly. These are all frames within
  0.002 Å of a multiple of 0.25 Å in x′, in x′ − L_z, or in L_z − x′, which
  includes every interval boundary c ± L/2 of the analysis grid.
- All other frames are rounded to a multiple of 2⁻¹⁰ Å, with an error of at
  most 2⁻¹¹ Å (0.00049 Å).
- As a result, every frame lies in the same RTA interval state as with the
  exact value. `encode2.py` verified this for all boundary sets and coordinate
  transformations of the analysis in every replica. RTA results from these
  files therefore equal those from the full-precision trajectories, although
  the files are not a lossless copy of them.
- The final step (`shrink3.py`) is lossless.

## Reading the files

[`read_packed.py`](read_packed.py) requires Python ≥ 3.9 and NumPy only:

```
python read_packed.py sc_water_bulk_r01.npz --info
python read_packed.py sc_water_bulk_r01.npz --out x.npy
python read_packed.py sc_water_bulk_r01.npz --slice 1000000::500 --out x_1ps.npy
```

From Python, `load_packed(path)` returns the full float64 array (0.82 GB).
The values are bit-identical to those of the decoder in the analysis scripts.

## Analysis

The scripts in [`analysis/<system>/`](analysis/) are the ones used for the
published bulk-window result. Apart from a three-line header, comments
without internal remarks, and the folder name of the converted original
windows in `bw_run3.py` (`old_windows_npy`), they are unchanged.

**Method.**

- The analysis uses [PDDA](https://github.com/mvondomaros-lab/pdda) with the
  settings of the original SC analysis: sampling period 0.002 ps; widths
  0.5–15 Å in steps of 0.5 Å; a 0.5 Å position grid; reflection symmetry about
  x = 0; blocking standard errors; and `select_profile` with a plateau
  tolerance of 0.05.
- The position grid extends to |x| = 47.5 Å.
- The first 2 ns of every replica (frames 0–999,999) are discarded.
- Each replica enters the estimate twice:
  - as x′ with walls at 32.0 Å and L_z − 32.0 Å, for intervals centered on the
    positive side;
  - as x′ − L_z, for intervals centered on the negative side.
- Intervals near L_z/2 therefore see continuous motion across the middle of the
  water slab.
- The bulk-window data are combined with the seven original ABF windows of each
  system.

| Script | Purpose |
| --- | --- |
| `rta_combined.py` | Grids, settings, old-window loader, and the mapping of replicas into the analysis frame |
| `bw_run3.py` | PDDA runs: one replica (`rep`), old windows, all replicas with and without the old windows (`combined`, `newall`), the new window alone (`newonly`), and the second half of each replica alone (`*_ext`); stores per-run integer exit-time sums |
| `bw_split3.py` | The same sums for time pieces of each replica |
| `bw_analysis3.py` | Aggregation of the per-replica sums, selection with `select_profile`, jackknife and bootstrap over replicas (2,000 resamples, seed 20261219), and output tables; tag `pooled` gives the 2–204 ns result |
| `run_reps3.sh`, `run_main3.sh` | Drivers that ran the steps above |

**Software.** The analysis ran with PDDA at commit
`398f4c26ae47a90a625a01a81d7be7f541be6949` with uncommitted changes in the
working tree. [`analysis/pdda_sources.md5`](analysis/pdda_sources.md5) records
the MD5 sums of the PDDA sources used. Compared with that commit:

- `pdda/rta.py`, `pdda/profiles.py`, and `pdda/__init__.py` differ only in
  docstrings and formatting;
- `pdda/statistics.py` and `notebooks/cache_helpers.py` are identical;
- `pdda/propagators.py`, which the RTA analysis does not use, has two small
  code changes.

**Paths.** The scripts refer to the original working folders: the packed files
as `../packed3/rNN.npz`, PDDA in `~/Projects/PDDA`, and outputs under
`../results3/`. The seven original ABF windows are read from PDDA's
`data/raw/sc_<system>/window_NN.z`.

## Not included

- The earlier run with the ABF bias built from zero, except for its final
  structures and pooled bias, which are the inputs of this run.
- The restrained simulations from which the earlier run started.
- Coordinate (DCD) trajectories, restart files, NAMD logs, per-segment ABF
  output, and the force and energy columns of the Colvars trajectories.
- x′ at full float64 precision; the release files are the encoded form
  described above.
- The seven original ABF windows of each system, which the combined analysis
  also uses.
- Outputs of the technical checks and analysis.

## License

These files are licensed under CC BY 4.0, as the rest of this repository (see
[`../LICENSE.md`](../LICENSE.md)). They contain no force-field parameter files;
the parameters are those of `../SC/<system>/parameters.prm`.
