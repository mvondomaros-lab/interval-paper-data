# Original ABF windows of the SC systems

Position trajectories of the seven original ABF windows of SC/water,
SC/acetone, and SC/6-MHO. The residence-time analysis (RTA) of the paper uses
them, alone and together with the bulk-window simulations in
[`../bulk-window/`](../bulk-window/). The inputs of these simulations are in
[`../SC/`](../SC/). The trajectories themselves are attached to the GitHub
release [`v1.0`](https://github.com/mvondomaros-lab/interval-paper-data/releases/tag/v1.0)
of this repository.

## Data files

```
sc_<system>_window_<NN>.npz    system = water, acetone, 6mho; NN = 01–07
```

The 21 files take 1.04 GB (26–71 MB per file). Each file holds x, the
coordinate of the paper (membrane center at 0), in Å at every MD step of one
window: one continuous trajectory with frames spaced by 2 fs (0.002 ps).
Repeated checkpoint frames at the joins between successive runs were removed
before packing.

| Window | Walls / Å | SC/water / ns | SC/acetone / ns | SC/6-MHO / ns |
| ---: | --- | ---: | ---: | ---: |
| 1 | −45 to −30 | 279 | 280 | 160 |
| 2 | −35 to −20 | 298 | 280 | 160 |
| 3 | −25 to −5 | 320 | 280 | 280 |
| 4 | −10 to 10 | 213 | 320 | 160 |
| 5 | 5 to 25 | 320 | 280 | 280 |
| 6 | 20 to 35 | 289 | 280 | 160 |
| 7 | 30 to 45 | 314 | 280 | 160 |

[`SHA256SUMS`](SHA256SUMS) lists the SHA-256 checksums of the files. To verify
a download, run `sha256sum -c SHA256SUMS` (Linux) or
`shasum -a 256 -c SHA256SUMS` (macOS) in the download folder. For every file,
[`manifest.tsv`](manifest.tsv) lists the window and its walls, size and
checksum, number of frames and duration, first, last, minimum, and maximum x,
the number of exactly stored frames, the offset x0, the largest quantization
error, and the size and checksum of the text file it was packed from.

## File format and precision

The files use the format of the bulk-window trajectories (see
[File format](../bulk-window/README.md#file-format)), with two differences: the
stored quantity is x instead of x′, and the offset `x0` differs from file to
file (the minimum of x rounded down to an integer, minus 1 Å).

- Frames within 0.002 Å of a multiple of 0.25 Å are stored exactly: they are
  bit-identical to the float64 value read from the source text (15 significant
  digits). All interval boundaries of the analysis (0.5 Å position grid, widths
  in steps of 0.5 Å) and all wall positions are multiples of 0.25 Å.
- All other frames are rounded to the nearest multiple of 2⁻¹⁰ Å. Their error
  is at most 2⁻¹¹ Å = 0.00049 Å.
- Every frame therefore lies on the same side of every interval boundary as
  with the exact values, and RTA results from these files equal those from the
  source text. The files are not a lossless copy of it.

[`pack_original.py`](pack_original.py) wrote the files. For every file it
decoded its own output and compared it with the source text: the exactly stored
frames are bit-identical, the largest error is 2⁻¹¹ Å, and no frame changes its
0.25 Å cell. As an end-to-end check, the RTA of the seven windows of each
system (`validate` mode of
[`../bulk-window/analysis/<system>/rta_combined.py`](../bulk-window/analysis/))
was repeated from the decoded files. Diffusivities, blocking standard errors,
and excess negative log-likelihoods are identical (zero difference) to the
analysis of the source text stored with PDDA, for all three systems.

## Reading the files

[`../bulk-window/read_packed.py`](../bulk-window/read_packed.py) reads these
files as well:

```
python read_packed.py sc_water_window_01.npz --info
python read_packed.py sc_water_window_01.npz --out x.npy
```

`load_packed(path)` returns the full float64 array (0.6–1.3 GB). The analysis
uses all frames of these windows. The analysis scripts expect them as
`window_NN.npy` in the folder given with `--npy-dir`.

## License

These files are licensed under CC BY 4.0, as the rest of this repository (see
[`../LICENSE.md`](../LICENSE.md)).
