#!/bin/bash
# Lossless int8-delta + zlib copy of the compact replica files of the extended SC/6-MHO run (shrink3.py, code
# identical to cluster/second6mho/shrink2.py), task k = replica rk. Copy of water/cluster3/shrink3.sbatch with
# 6-MHO paths. 1 core, CPU only.
#SBATCH --job-name=bw3-6mho-shrink
#SBATCH --account=ag_domaros
#SBATCH --array=1-16
#SBATCH --time=00:20:00
#SBATCH --cpus-per-task=1
#SBATCH --mem=6G
#SBATCH --output=/home/domaros/Projects/binsize-revision1-bulkwindow/logs3-6mho/%x-%A_%a.log
set -eo pipefail
module purge
P=/home/domaros/Projects/binsize-revision1-bulkwindow
S=/scratch_shared/domaros/binsize-revision1-bulkwindow
PY=/home/domaros/Projects/binsize-revision1-w7/.pixi/envs/default/bin/python
R=$(printf 'r%02d' "$SLURM_ARRAY_TASK_ID")
mkdir -p $S/compact3z-6mho $P/results3-6mho/compact3z
$PY $P/cluster3-6mho/shrink3.py $S/compact3-6mho/$R.npz $S/compact3z-6mho/$R.npz
cp $S/compact3z-6mho/$R.npz $S/compact3z-6mho/${R}_shrink.json $P/results3-6mho/compact3z/
md5sum $S/compact3z-6mho/$R.npz $P/results3-6mho/compact3z/$R.npz
