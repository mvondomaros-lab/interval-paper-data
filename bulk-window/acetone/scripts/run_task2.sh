#!/bin/bash
# SC/acetone bulk window, SECOND run: as run_task.sh of the first run, except
# that segment 1 of every replica starts from the first-run end state of the same replica
# (STARTDIR/<start_id>.coor/.xsc, copies of first-run seg003/run.coor/.xsc) and loads the pooled ABF
# of all 16 first-run replicas (POOLDIR/<replica>.colvars.state, written by pool_bias2.py).
# Segments 2.. chain from the replica's own previous segment, as in the first run.
# One array task = STREAMS replicas run concurrently on one GPU. Resumable: segments with DONE are skipped.
#
# Environment (defaults = production):
#   TSV       replica list (header; columns replica_id, start_id); task k takes rows (k-1)*STREAMS+1..k*STREAMS
#   STARTDIR  directory with <start_id>.coor/.xsc         POOLDIR  directory with <replica>.colvars.state, POOLED_OK
#   SEGMENTS  segments per replica (3)    NSTEPS  steps per segment (17000000 = 34 ns)
#   STREAMS   concurrent runs on the GPU (4)  CORES  cores per run (1)  MPS  1 = private MPS daemon
#   CVTEMPLATE prod | walltest (prod)   DCDFREQ (50000)  EFREQ (50000)
#   OUT       /scratch_shared/domaros/binsize-revision1-bulkwindow/acetone/prod2 (must not be a first-run directory)
# Layout: OUT/<replica>/seg<NNN>/{md.namd, colvars.in, run.log, run.colvars.traj, run.coor, run.xsc,
#         run.colvars.state, run.*.grad/count/pmf, DONE}. A failed segment is left in place
#         (seg<NNN>.failN after a retry) and the stream stops with exit status 1.
set -euo pipefail
P=/home/domaros/Projects/binsize-revision1-bulkwindow/acetone
TSV=${TSV:-$P/cluster/prod2_replicas.tsv}; STARTDIR=${STARTDIR:-$P/starts2}; POOLDIR=${POOLDIR:-$P/pool2}
SEGMENTS=${SEGMENTS:-3}; NSTEPS=${NSTEPS:-17000000}
STREAMS=${STREAMS:-4}; CORES=${CORES:-1}; MPS=${MPS:-1}
CVTEMPLATE=${CVTEMPLATE:-prod}; DCDFREQ=${DCDFREQ:-50000}; EFREQ=${EFREQ:-50000}
OUT=${OUT:-/scratch_shared/domaros/binsize-revision1-bulkwindow/acetone/prod2}
PY=/home/domaros/Projects/binsize-revision1-w7/.pixi/envs/default/bin/python
TASK=${SLURM_ARRAY_TASK_ID:?}
die() { echo "ERROR bulkwindow2: $*" >&2; exit 1; }

case $OUT in */prod2|*/prod2/*|*/tests2/*) ;; *) die "OUT=$OUT is not a second-run directory (prod2, tests2)";; esac
[[ -f $POOLDIR/POOLED_OK ]] || die "no $POOLDIR/POOLED_OK: run pool2.sbatch first"

mapfile -t ROWS < <(awk -F'\t' -v a=$(( (TASK - 1) * STREAMS + 1 )) -v b=$(( TASK * STREAMS )) \
  'NR > 1 && NF >= 2 { n++; if (n >= a && n <= b) print }' "$TSV")
(( ${#ROWS[@]} )) || die "task $TASK: no rows in $TSV"
echo "bulkwindow2: task $TASK: ${#ROWS[@]} replicas x $SEGMENTS segments x $NSTEPS steps, $STREAMS streams," \
  "MPS=$MPS, OUT=$OUT, POOLDIR=$POOLDIR, host $(hostname -s)," \
  "GPU $(nvidia-smi --query-gpu=name --format=csv,noheader 2>&1 | head -1)"
mapfile -t CPUS < <(awk '/^Cpus_allowed_list/ {n = split($2, r, ","); for (i = 1; i <= n; i++) {
  m = split(r[i], ab, "-"); for (c = ab[1]; c <= (m > 1 ? ab[2] : ab[1]); c++) print c } }' /proc/self/status)
(( ${#CPUS[@]} >= STREAMS * CORES )) || die "job has ${#CPUS[@]} cores, needs $((STREAMS * CORES))"

# new seed prefix: velocities and thermostat noise differ from the first run
seed_of() { echo $(( 16#$(printf 'bulkwindow2-acetone:%s:%s' "$1" "$2" | md5sum | cut -c1-7) )); }

check_seg() {  # check_seg <dir> <first> <state> ; prints reason on failure
  local d=$1 first=$2 state=$3 last pat
  grep -q '^WallClock:' "$d/run.log" || { echo "no WallClock line"; return 1; }
  pat='^(ERROR|FATAL)|^colvars: Error|Colvars error|FATAL ERROR|Charm\+\+ fatal error|EXITING'
  if grep -E -q "$pat" "$d/run.log"; then echo "error in log: $(grep -E -m1 "$pat" "$d/run.log")"; return 1; fi
  grep -q -F "colvars: Loading state from text file \"$state\"" "$d/run.log" || { echo "state $state not loaded"; return 1; }
  grep -q -E "colvars: +Restarted abf bias .* with step number $first\.?\$" "$d/run.log" \
    || { echo "abf not restarted at step $first"; return 1; }
  last=$(awk '!/^#/ && NF {s = $1} END {print s}' "$d/run.colvars.traj")
  [[ $last == $(( first + NSTEPS )) ]] || { echo "colvars.traj ends at step $last, not $(( first + NSTEPS ))"; return 1; }
  "$PY" "$P/cluster/check_coor.py" "$d/run.coor" "$d/run.xsc" || { echo "coordinates drifted too far"; return 1; }
}

run_replica() {  # run_replica <row> <pemap>
  local rep start s d prev first seed coor xsc state t0 t1 why
  IFS=$'\t' read -r rep start _ <<< "$1"
  for (( s = 1; s <= SEGMENTS; s++ )); do
    d=$OUT/$rep/$(printf 'seg%03d' "$s")
    [[ -f $d/DONE ]] && { echo "skip $rep seg $s (DONE)"; continue; }
    first=$(( (s - 1) * NSTEPS ))
    if (( s == 1 )); then
      coor=$STARTDIR/$start.coor; xsc=$STARTDIR/$start.xsc; state=$POOLDIR/$rep.colvars.state
    else
      prev=$OUT/$rep/$(printf 'seg%03d' $((s - 1)))
      [[ -f $prev/DONE ]] || die "$rep seg $s: previous segment not DONE"
      coor=$prev/run.coor; xsc=$prev/run.xsc; state=$prev/run.colvars.state
    fi
    for f in "$coor" "$xsc" "$state"; do [[ -f $f ]] || die "$rep seg $s: missing $f"; done
    if [[ -e $d ]]; then n=1; while [[ -e $d.fail$n ]]; do n=$((n + 1)); done; mv "$d" "$d.fail$n"; fi
    seed=$(seed_of "$rep" "$s")
    "$P/cluster/fill2.sh" "$CVTEMPLATE" "$coor" "$xsc" "$seed" "$first" "$NSTEPS" "$DCDFREQ" "$EFREQ" "$state" "$d"
    cd "$d"
    t0=$(date +%s.%N)
    if ! namd3 +p"$CORES" +pemap "$2" +setcpuaffinity +devices 0 md.namd > run.log 2>&1; then
      die "$rep seg $s: namd3 exit status non-zero; see $d/run.log"
    fi
    t1=$(date +%s.%N)
    why=$(check_seg "$d" "$first" "$state") || die "$rep seg $s: $why"
    printf 'seed=%s wall_s=%.1f host=%s gpu=%s streams=%s cores=%s mps=%s %s state=%s\n' "$seed" \
      "$(echo "$t1 - $t0" | bc)" "$(hostname -s)" \
      "$(nvidia-smi --query-gpu=name --format=csv,noheader 2>/dev/null | head -1 | tr ' ' _)" \
      "$STREAMS" "$CORES" "$MPS" "$(why=$("$PY" "$P/cluster/check_coor.py" run.coor run.xsc); echo "$why")" \
      "$state" > "$d/DONE"
    echo "done $rep seg $s: $(cat "$d/DONE")"
  done
}

if (( STREAMS > 1 && MPS == 1 )); then
  export CUDA_MPS_PIPE_DIRECTORY=$(mktemp -d -p "${TMPDIR:-/tmp}" mps-pipe.XXXX)
  export CUDA_MPS_LOG_DIRECTORY=$(mktemp -d -p "${TMPDIR:-/tmp}" mps-log.XXXX)
  nvidia-cuda-mps-control -d || die "could not start MPS daemon"
  trap 'echo quit | nvidia-cuda-mps-control || true' EXIT
fi
pids=()
for (( i = 0; i < ${#ROWS[@]}; i++ )); do
  pemap=$(IFS=,; echo "${CPUS[*]:$((i * CORES)):$CORES}")
  run_replica "${ROWS[$i]}" "$pemap" & pids+=($!)
done
status=0
for p in "${pids[@]}"; do wait "$p" || status=1; done
(( status == 0 )) || die "task $TASK: at least one replica failed"
echo "bulkwindow2: task $TASK finished"
