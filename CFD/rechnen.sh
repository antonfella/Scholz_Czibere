#!/bin/bash
#
# MHN-1680 rechnen.  ./rechnen.sh [FALL] [KERNE]
set +e
BRC=""
for k in /usr/lib/openfoam/openfoam2*/etc/bashrc /opt/openfoam2*/etc/bashrc; do
    [ -f "$k" ] && BRC="$k"
done
source "$BRC"
set -e

HIER="$(cd "$(dirname "$0")" && pwd)"
FALL="${1:-$HIER/lauf}"
KERNE="${2:-12}"
cd "$FALL"

rm -rf processor* log.* [1-9]* 2>/dev/null || true

echo "== decomposePar =="
decomposePar -force > log.decomposePar 2>&1
tail -2 log.decomposePar

echo "== simpleFoam ($KERNE Kerne) =="
mpirun -np "$KERNE" simpleFoam -parallel > log.simpleFoam 2>&1 &
PID=$!
echo "  laeuft (PID $PID), Fortschritt: tail -f $FALL/log.simpleFoam"
wait $PID || true

echo
echo "---------------- Ergebnis ----------------"
grep -E "^Time = " log.simpleFoam | tail -1
echo
echo "AMI-Gewichte (muessen nahe 1 liegen):"
grep -i -A3 "AMI: Patch source" log.simpleFoam | head -12 || echo "  (nicht gefunden)"
echo
echo "Drehmoment um z, letzte Ausgabe (eine Schaufel, Nm):"
DAT=$(ls -t postProcessing/kraefte/*/moment.dat 2>/dev/null | head -1)
[ -n "$DAT" ] && tail -1 "$DAT" || echo "  (keine Kraftdaten)"
echo
tail -25 log.simpleFoam
