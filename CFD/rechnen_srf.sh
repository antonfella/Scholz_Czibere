#!/bin/bash
# SRF-Fall rechnen.  ./rechnen_srf.sh [KERNE] [FALL]
set +e
for k in /usr/lib/openfoam/openfoam2*/etc/bashrc; do [ -f "$k" ] && source "$k"; done
set -e
KERNE="${1:-12}"
HIER="$(cd "$(dirname "$0")" && pwd)"
FALL="${2:-$HIER/lauf_srf}"
[[ "$FALL" = /* ]] || FALL="$HIER/$FALL"
cd "$FALL"
rm -rf processor* log.decomposePar log.SRF* 2>/dev/null || true
decomposePar -force > log.decomposePar 2>&1
mpirun -np "$KERNE" SRFSimpleFoam -parallel > log.SRFSimpleFoam 2>&1
reconstructPar -latestTime > log.reconstructPar 2>&1
echo "Ende bei $(grep '^Time = ' log.SRFSimpleFoam | tail -1)"
tail -8 log.SRFSimpleFoam
