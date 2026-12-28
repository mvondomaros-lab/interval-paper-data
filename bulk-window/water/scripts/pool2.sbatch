#!/bin/bash
# SC/water bulk window, second run: pool the ABF of the 16 first-run replicas at the end of seg003
# and copy their end coordinates/box to starts2/. Refuses unless all 16 seg003/DONE exist.
#SBATCH --job-name=bulkwin2-pool-water
#SBATCH --account=ag_domaros
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --output=/home/domaros/Projects/binsize-revision1-bulkwindow/water/logs/%x-%j.log
set -euo pipefail
P=/home/domaros/Projects/binsize-revision1-bulkwindow/water
/home/domaros/Projects/binsize-revision1-w7/.pixi/envs/default/bin/python "$P/cluster/pool_bias2.py" \
  /scratch_shared/domaros/binsize-revision1-bulkwindow/water/prod "$P/cluster/prod2_replicas.tsv" \
  "$P/pool2" "$P/starts2" water_bulk_abf 3 17000000
