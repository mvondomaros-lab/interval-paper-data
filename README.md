# Simulation inputs for interval-width selection in the residence-time approach

Molecular dynamics inputs accompanying:

> Michael von Domaros, Rinto Thomas, and Praveen Ranganath Prabhakar.
> **Choosing Spatial Resolution in the Residence-Time Approach to Local Diffusivity.**
> arXiv:2610.29703 (2026).
> [Preprint and Supporting Information](https://arxiv.org/abs/2610.29703) ·
> [DOI](https://doi.org/10.48550/arXiv.2610.29703)

## Contents

Coordinates, topologies, force-field parameters, periodic-cell information,
and NAMD/Colvars configurations for the following systems:

| Directory | System |
| --- | --- |
| [`POPC100/`](POPC100/) | Water in a 100-lipid POPC bilayer at 308 K; new RTA sampling |
| [`POPC72/`](POPC72/) | Water in a 72-lipid POPC bilayer at 310 K; earlier reference system |
| [`SC/water/`](SC/water/) | Water in a model stratum corneum lipid barrier |
| [`SC/acetone/`](SC/acetone/) | Acetone in the same barrier |
| [`SC/6mho/`](SC/6mho/) | 6-Methyl-5-hepten-2-one (6-MHO) in the same barrier |

Simulation protocols and analysis details are given in the paper and Supporting
Information. Analysis is implemented in [PDDA](https://github.com/mvondomaros-lab/pdda).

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
95.1438 Å. For acetone, the box length of 95.359 Å agrees with the Supporting
Information, but we found no simulation log that confirms it; the preserved
restrained simulations of the same system use 95.1438 Å.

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
  previous segment from restart files. Set `restart` to the folder with these
  files. `SC/water/abf.conf` and `SC/6mho/abf.conf` also expect `base`, with the
  input files in `$base/Config/`.
- To start a first segment instead, comment out `binCoordinates`,
  `binVelocities`, the restart `extendedSystem`, `colvarsInput`, and
  `reinitvels`, and activate the commented `extendedSystem` and `temperature`
  lines.
- Each segment has 20,000,000 steps of 2 fs, or 40 ns. The comment in
  `SC/water/abf.conf` that says 100 ns is incorrect.

## Citation

Please cite the paper above when using these inputs. Machine-readable citation
metadata is provided in [`CITATION.cff`](CITATION.cff).

Related studies:

- Original RTA methodology: [Thomas et al., JCTC (2026)](https://doi.org/10.1021/acs.jctc.6c00645).
- Earlier SC transport study: [Thomas et al., ACS ES&T Air (2026)](https://doi.org/10.1021/acsestair.5c00412).
- Inputs accompanying the original RTA study: [`rta-paper-data`](https://github.com/mvondomaros-lab/rta-paper-data).
