#!/bin/bash
# Extended second SC/6-MHO bulk-window run (seg001-006, 0-204 ns): technical check + packing + compact
# encoding, task k = replica rk. Copy of water/cluster3/check_pack3.sbatch with 6-MHO paths (6-MHO lives at the
# root of binsize-revision1-bulkwindow/). Reads prod2/, prod/ (first run), pool2/, starts2/, templates2/, inputs/;
# writes only the new folders packed3-6mho/, compact3-6mho/ (scratch) and results3-6mho/ (home). 1 core per task, CPU only.
#SBATCH --job-name=bw3-6mho-check
#SBATCH --account=ag_domaros
#SBATCH --array=1-16
#SBATCH --time=00:40:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=20G
#SBATCH --output=/home/domaros/Projects/binsize-revision1-bulkwindow/logs3-6mho/%x-%A_%a.log
set -eo pipefail
module purge
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
P=/home/domaros/Projects/binsize-revision1-bulkwindow
S=/scratch_shared/domaros/binsize-revision1-bulkwindow
PY=/home/domaros/Projects/binsize-revision1-w7/.pixi/envs/default/bin/python
R=$(printf 'r%02d' "$SLURM_ARRAY_TASK_ID")
/usr/bin/time -v $PY $P/cluster3-6mho/check_pack3.py $S/prod2 $S/prod $P/pool2 $P/starts2 $P/inputs/structure.psf \
  $P/templates2/colvars_prod.in $S/packed3-6mho $S/compact3-6mho $P/results3-6mho $R
mkdir -p $P/results3-6mho/compact
cp $S/compact3-6mho/$R.npz $S/compact3-6mho/${R}_encode.json $P/results3-6mho/compact/
md5sum $S/packed3-6mho/$R.npy $S/compact3-6mho/$R.npz $P/results3-6mho/compact/$R.npz
