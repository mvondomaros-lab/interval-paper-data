#!/bin/bash
# interval-paper-data: copy of the SC/6-MHO bulk-window analysis script run_main3.sh, as run for the pooled
# 0-204 ns result (first 2 ns of each replica discarded). Everything below this header is unchanged.
# Paths in the code refer to the original working folders; see bulk-window/README.md.
# (SC/6-MHO: copy of water analysis3/run_main3.sh; 6-MHO analysis2/run_main2.sh is identical to water analysis2/run_main2.sh.) Pooled PDDA runs, one at a time (memory).
cd "$(dirname "$0")"
PY=~/Projects/PDDA/.pixi/envs/default/bin/python
O=../results3/p3
mkdir -p $O
run() { /usr/bin/time -l $PY -B "$@" > $O/log_$(echo "$@" | tr ' /' '__').txt 2>&1 || echo "FAILED $*"; }
run bw_run3.py oldext
run bw_run3.py oldwin 1
run bw_run3.py oldwin 7
run bw_split3.py oldwin 1
run bw_split3.py oldwin 7
while [ ! -f $O/REPS_DONE ]; do sleep 30; done
run bw_run3.py combined
run bw_run3.py combined_ext
run bw_run3.py newall
run bw_run3.py newall_ext
run bw_run3.py newonly
echo finished
