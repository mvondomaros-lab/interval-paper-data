#!/bin/bash
# Lossless int8-delta + zlib copy of the compact replica files of the extended SC/water run (shrink3.py = copy of
# cluster/second/shrink2.py), task k = replica rk. Copy of acetone/cluster3/shrink3.sbatch with water paths. 1 core, CPU only.
#SBATCH --job-name=bw3-water-shrink
#SBATCH --account=ag_domaros
#SBATCH --array=1-16
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --output=/home/domaros/Projects/binsize-revision1-bulkwindow/water/logs3/%x-%A_%a.log
set -eo pipefail
module purge
P=/home/domaros/Projects/binsize-revision1-bulkwindow/water
S=/scratch_shared/domaros/binsize-revision1-bulkwindow/water
PY=/home/domaros/Projects/binsize-revision1-w7/.pixi/envs/default/bin/python
R=$(printf 'r%02d' "$SLURM_ARRAY_TASK_ID")
mkdir -p $S/compact3z $P/results3/compact3z
$PY $P/cluster3/shrink3.py $S/compact3/$R.npz $S/compact3z/$R.npz
cp $S/compact3z/$R.npz $S/compact3z/${R}_shrink.json $P/results3/compact3z/
md5sum $S/compact3z/$R.npz $P/results3/compact3z/$R.npz
