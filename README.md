# Simulation inputs and position trajectories for interval-width selection in the residence-time approach

Molecular dynamics inputs and position trajectories accompanying:

> Michael von Domaros, Rinto Thomas, and Praveen Ranganath Prabhakar.
> **Spatial Resolution and Validity of Local Diffusion Models in Membranes.**
> arXiv:2610.29703 (2026).
> [Preprint and Supporting Information](https://arxiv.org/abs/2610.29703) ·
> [DOI](https://doi.org/10.48550/arXiv.2610.29703)

## Contents

Coordinates, topologies, force-field parameters, periodic-cell information,
and NAMD/Colvars configurations for the following systems:

| Directory | System | Atoms | T / K | Box / Å |
| --- | --- | ---: | ---: | --- |
| [`POPC100/`](POPC100/) | Water in a 100-lipid POPC bilayer with 8,330 water molecules; new RTA sampling | 38,390 | 308 | 58.44 × 58.44 × 109.23 |
| [`POPC72/`](POPC72/) | Water in a 72-lipid POPC bilayer with 2,967 water molecules; system of the earlier RTA study | 18,549 | 310 | 48.43 × 48.43 × 76.34 |
| [`SC/water/`](SC/water/) | Water in a model stratum corneum (SC) lipid barrier | 32,940 | 305.15 | 57.147 × 57.147 × 95.144 |
| [`SC/acetone/`](SC/acetone/) | Acetone in the same barrier | 32,950 | 305.15 | 57.147 × 57.147 × 95.359 |
| [`SC/6mho/`](SC/6mho/) | 6-Methyl-5-hepten-2-one (6-MHO) in the same barrier | 32,963 | 305.15 | 57.147 × 57.147 × 95.144 |

The SC barrier contains 200 lipids (68 ceramide NS 24:0, 66 cholesterol, and
66 lignoceric acid) and 4,800 water molecules. Water counts include the tagged
water permeant. Box lengths are rounded from `box.xsc`; the last one is along
the membrane normal (z).

Each directory contains:

| File | Content |
| --- | --- |
| `structure.psf` | Topology (X-PLOR PSF; extended format for acetone and 6-MHO) |
| `coordinates.pdb` | Starting coordinates |
| `box.xsc` | Orthorhombic periodic cell (NAMD extended-system file) |
| `parameters.prm` | All parameters of the system in one file: CHARMM36 lipids, CHARMM-modified TIP3P water, and CGenFF for acetone and 6-MHO |
| `colvars.in` | Colvars input: collective variable, ABF bias, and harmonic walls |
| `abf.conf` | NAMD configuration for one ABF segment |

Trajectories, restart files, ABF gradients, and run files for equilibration
and unbiased MD are not included, with two exceptions.
[`bulk-window/`](bulk-window/) documents the bulk-window ABF simulations of the
three SC systems, in which the permeant is confined to the water phase
(32.0 Å ≤ x′ ≤ L_z − 32.0 Å; 16 replicas × 204 ns per system). It contains
their inputs, starting structures, starting bias, run and analysis scripts,
and checksums. Their position trajectories (x′ at every 2 fs step, 48 files,
2.5 GB) are assets of the GitHub release [`v1.0`](https://github.com/mvondomaros-lab/interval-paper-data/releases/tag/v1.0)
and are read with [`bulk-window/read_packed.py`](bulk-window/read_packed.py).
[`original-windows/`](original-windows/) documents the position trajectories
of the seven original ABF windows of each SC system (x at every 2 fs step,
21 files, 1.0 GB), which are assets of the same release.
Simulation protocols and analysis details are given in the paper and
Supporting Information. Analysis is implemented in
[PDDA](https://github.com/mvondomaros-lab/pdda).

## Conventions

- Units are those of NAMD and Colvars: Å, kcal/mol, K, and fs.
- The membrane normal is the z axis of the files. The coordinate x of the paper
  is the Colvars `distanceZ` variable: the z component of the vector from the
  center of mass of the reference group to that of the permeant, taken at the
  nearest periodic image. The reference group consists of all lipid heavy
  atoms. The permeant group consists of all permeant atoms: atoms 38388–38390
  in POPC100, 1–3 in POPC72, 27079–27081 in SC/water, 32941–32950 in
  SC/acetone, and 32941–32963 in SC/6mho (numbered from 1).
- `colvars.in` uses bins of 0.1 Å, applies the full ABF bias after 1,000
  samples per bin, and writes x every step (2 fs). Colvars divides wall force
  constants by the squared colvar width, so `WallConstant 5.0` with a width of
  0.1 Å corresponds to 500 kcal/mol/Å².
- ABF samples −54.1 to 54.1 Å in POPC100 and −38 to 38 Å in POPC72, with walls
  at these bounds.
- NAMD resolves relative file names from the directory of the configuration
  file.

## Software

The simulations require NAMD with Colvars. The Supporting Information lists
NAMD 3.0.1 for the POPC ABF sampling and NAMD 3.0.3 for all other new
simulations, each with its bundled Colvars; the input files themselves record
no version. `CUDASOAintegrate` in `POPC100/abf.conf` requires the GPU-resident mode of
NAMD 3.

## Running the POPC inputs

- `POPC72/abf.conf` starts a first segment from `coordinates.pdb` and `box.xsc`
  and runs as shipped: 40,000,000 steps of 2 fs, or 80 ns.
- `POPC100/abf.conf` continues a previous segment. Set `restart` to the folder
  with `abf_popc_wat.restart.coor`, `.vel`, and `.xsc`. The Colvars state
  `abf_popc_wat.restart.colvars.state` is read from the directory of
  `abf.conf`, not from `$restart`.
- To start a first POPC100 segment instead, comment out `binCoordinates`,
  `binVelocities`, the restart `extendedSystem`, and `colvarsInput`, and
  activate the commented `extendedSystem` and `temperature` lines.
  `coordinates.pdb` contains no cell, so `box.xsc` is required.
- Each POPC100 segment runs 1,500,000 steps (3 ns), but restart files are
  written every 1,000,000 steps. A segment that continues from the `.restart`
  files therefore starts at step 1,000,000 of the previous one, and the chain
  advances by 2 ns per segment.

## Notes on the SC inputs

**Systems.** The acetone and 6-MHO structure files were replaced in December
2026. The earlier files belonged to slightly smaller systems (4,785 and 4,772
water molecules) and did not match the atom indices in `colvars.in`. The
current files contain 4,800 water molecules, as stated in the Supporting
Information, and match `colvars.in` (32,950 atoms for acetone, 32,963 for
6-MHO).

**How the files were identified.** The original ABF run folders of acetone and
6-MHO no longer exist. The systems were identified by the water count, the atom
numbering, and the box length along the membrane normal. For 6-MHO, logs of
restrained simulations of the same system confirm the box length of
95.1438 Å. For acetone, `box.xsc` holds 95.359 Å, but we found no simulation
log that confirms it; the preserved restrained simulations and the bulk-window
simulations of the same system use 95.1438 Å, the value listed in the
Supporting Information.

**6-MHO starting coordinates.** `SC/6mho/coordinates.pdb` is a new starting
structure, the final frame of a restrained simulation centered at x = −40 Å. It
is not the starting structure of the published simulations. The earlier
coordinates placed 6-MHO at x = +3.4 Å, outside the −45 to −30 Å window defined
in `colvars.in`.

**Running ABF.**

- `colvars.in` defines the first window. For the others, change the
  boundaries and walls and start from a configuration inside the window. The
  windows are −45 to −30, −35 to −20, −25 to −5, −10 to 10, 5 to 25, 20 to 35,
  and 30 to 45 Å.
- The three `abf.conf` files use the same simulation settings. They continue a
  previous segment. Set `restart` to the folder with its final coordinates,
  velocities, and cell (`NAME.coor`, `.vel`, `.xsc`) and its Colvars state
  (`NAME.restart.colvars.state`), where `NAME` is `water_abf`, `acetone_abf`,
  or `6mho_abf`. `SC/water/abf.conf` and `SC/6mho/abf.conf` also expect `base`
  and read the structure, coordinates, and parameters from `$base/Config/`;
  `colvars.in` is read from the directory of `abf.conf`.
- To start a first segment instead, comment out `binCoordinates`,
  `binVelocities`, the restart `extendedSystem`, `colvarsInput`, and
  `reinitvels`, and activate the commented `extendedSystem` and `temperature`
  lines.
- Each segment has 20,000,000 steps of 2 fs, or 40 ns, and draws new
  velocities at its start (`reinitvels`). In `SC/water/abf.conf`, the comment
  that says 100 ns is incorrect, as are the comments that say PME is evaluated
  every step (it is evaluated every 2 steps) and that energies are written
  every 5,000 steps (every 50,000).

## License

The files in this repository are licensed under the Creative Commons
Attribution 4.0 International license (CC BY 4.0), with one exception: the
`parameters.prm` files. They contain CHARMM36 and CGenFF force-field
parameters, which belong to their developers and are not covered by this
license. See [`LICENSE.md`](LICENSE.md).

## Citation

Please cite the paper above when using these inputs. Machine-readable citation
metadata is provided in [`CITATION.cff`](CITATION.cff).

Related studies:

- Original RTA methodology: [Thomas et al., JCTC (2026)](https://doi.org/10.1021/acs.jctc.6c00645).
- Enhanced-sampling study of skin-oil oxidation products in the SC barrier: [Thomas et al., J. Phys. Chem. B (2025)](https://doi.org/10.1021/acs.jpcb.4c08090).
- Earlier SC transport study: [Thomas et al., ACS ES&T Air (2026)](https://doi.org/10.1021/acsestair.5c00412).
- Inputs accompanying the original RTA study: [`rta-paper-data`](https://github.com/mvondomaros-lab/rta-paper-data).
