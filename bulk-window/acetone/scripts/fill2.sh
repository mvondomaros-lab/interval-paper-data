#!/bin/bash
# fill2.sh <colvars template name> <coor> <xsc> <seed> <first step> <nsteps> <dcdfreq> <efreq> <state> <run dir>
# Second run: as fill.sh, but templates from templates2/ (byte-identical copies of the first-run
# templates/) and a colvars state is always loaded (segment 1: pooled first-run ABF).
set -euo pipefail
T=/home/domaros/Projects/binsize-revision1-bulkwindow/acetone/templates2
[[ -f $9 ]] || { echo "fill2.sh: no state file $9" >&2; exit 1; }
mkdir -p "${10}"
ci="colvarsInput       $9"
sed -e "s|@COOR@|$2|" -e "s|@XSC@|$3|" -e "s|@SEED@|$4|" -e "s|@FIRST@|$5|" -e "s|@NSTEPS@|$6|" \
    -e "s|@DCDFREQ@|$7|" -e "s|@EFREQ@|$8|" -e "s|@COLVARSINPUT@|$ci|" "$T/md.namd" > "${10}/md.namd"
cp "$T/colvars_$1.in" "${10}/colvars.in"
if grep -q @ "${10}/md.namd"; then echo "fill2.sh: unfilled placeholder in ${10}/md.namd" >&2; exit 1; fi
