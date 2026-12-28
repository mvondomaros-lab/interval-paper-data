#!/bin/bash
# SC/acetone bulk window, second run: pool the ABF of the 16 first-run replicas at the end of seg003
# and copy their end coordinates/box to starts2/. Refuses unless all 16 seg003/DONE exist.
#SBATCH --job-name=bulkwin2-pool-acetone
#SBATCH --account=ag_domaros
#SBATCH --time=00:10:00
#SBATCH --cpus-per-task=1
#SBATCH --output=/home/domaros/Projects/binsize-revision1-bulkwindow/acetone/logs/%x-%j.log
set -euo pipefail
P=/home/domaros/Projects/binsize-revision1-bulkwindow/acetone
/home/domaros/Projects/binsize-revision1-w7/.pixi/envs/default/bin/python "$P/cluster/pool_bias2.py" \
  /scratch_shared/domaros/binsize-revision1-bulkwindow/acetone/prod "$P/cluster/prod2_replicas.tsv" \
  "$P/pool2" "$P/starts2" acetone_bulk_abf 3 17000000
