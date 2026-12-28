#!/bin/bash
# interval-paper-data: copy of the SC/6-MHO bulk-window analysis script run_reps3.sh, as run for the pooled
# 0-204 ns result (first 2 ns of each replica discarded). Everything below this header is unchanged.
# Paths in the code refer to the original working folders; see bulk-window/README.md.
# (SC/6-MHO: copy of water analysis3/run_reps3.sh; 6-MHO: all 16 replicas, r01 included.) Per-replica PDDA runs (bw_run3.py rep, 2-204 ns) and
# time pieces / contiguous ranges (bw_split3.py new), two at a time.
cd "$(dirname "$0")"
PY=~/Projects/PDDA/.pixi/envs/default/bin/python
mkdir -p ../results3/p3/split
for k in $(seq -w 1 16); do echo "rep r$k"; done | xargs -P 2 -I{} sh -c 'set -- {}; '"$PY"' -B bw_run3.py $1 $2 > ../results3/p3/log_$1_$2.txt 2>&1'
for k in $(seq -w 1 16); do echo "new r$k"; done | xargs -P 2 -I{} sh -c 'set -- {}; '"$PY"' -B bw_split3.py $1 $2 > ../results3/p3/split/log_$1_$2.txt 2>&1'
touch ../results3/p3/REPS_DONE
echo finished
