#!/bin/bash
# Extended second SC/water bulk-window run (seg001-006, 0-204 ns): technical check + packing + compact
# encoding, task k = replica rk. Copy of acetone/cluster3/check_pack3.sbatch with water paths
# (water/cluster3/check_pack3.py). Reads water/prod2/, water/prod/ (first run), water/pool2/, water/starts2/,
# water/templates2/; writes only the new folders water/packed3/, water/compact3/ (scratch) and water/results3/
# (home). 1 core per task, CPU only.
#SBATCH --job-name=bw3-water-check
#SBATCH --account=ag_domaros
#SBATCH --array=1-16
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --output=/home/domaros/Projects/binsize-revision1-bulkwindow/water/logs3/%x-%A_%a.log
set -eo pipefail
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=/home/domaros/Projects/binsize-revision1-bulkwindow/water
S=/scratch_shared/domaros/binsize-revision1-bulkwindow/water
PY=/home/domaros/Projects/binsize-revision1-w7/.pixi/envs/default/bin/python
R=$(printf 'r%02d' "$SLURM_ARRAY_TASK_ID")
/usr/bin/time -v $PY $P/cluster3/check_pack3.py $S/prod2 $S/prod $P/pool2 $P/starts2 $P/inputs/structure.psf \
  $P/templates2/colvars_prod.in $S/packed3 $S/compact3 $P/results3 $R
mkdir -p $P/results3/compact
cp $S/compact3/$R.npz $S/compact3/${R}_encode.json $P/results3/compact/
md5sum $S/packed3/$R.npy $S/compact3/$R.npz $P/results3/compact/$R.npz
