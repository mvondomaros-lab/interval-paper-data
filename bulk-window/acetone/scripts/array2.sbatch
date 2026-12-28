#!/bin/bash
# SC/acetone bulk window, SECOND run (pooled first-run ABF).
# One array task = 4 replicas sharing one GPU (MPS); 4 tasks = 16 replicas x 3 x 34 ns.
# Same resource request and node exclusions as the first run (array.sbatch + its sbatch line).
# Defaults are production; see run_task2.sh. Requires pool2/POOLED_OK (pool2.sbatch).
#SBATCH --job-name=bulkwin2-acetone
#SBATCH --account=ag_domaros
#SBATCH --array=1-4
#SBATCH --time=3-00:00:00
#SBATCH --cpus-per-task=4
#SBATCH --gpus=1
#SBATCH --exclude=gpunode[01-03],gpunode08,gpunode21
#SBATCH --output=/home/domaros/Projects/binsize-revision1-bulkwindow/acetone/logs/%x-%A_%a.log

module purge
module use /home/domaros/marc3a/modules
module load namd3
/home/domaros/marc3a/jobs/gpu-link-check.sh
/home/domaros/Projects/binsize-revision1-bulkwindow/acetone/cluster/run_task2.sh
