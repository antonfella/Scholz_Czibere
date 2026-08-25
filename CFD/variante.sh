#!/bin/bash
#
# Eine Variante des Loeserfalls frisch rechnen.
#
#   ./variante.sh NAME ITERATIONEN [sed-Ausdruck fuer constant/MRFProperties]
#
# Beispiel:
#   ./variante.sh nur_kranz 800 's/(shroud inlet outlet)/(shroud)/'
#
# Startet IMMER bei Zeit 0 -- sonst uebernimmt der Fall stillschweigend das
# Ergebnis des Vorlaufs und rechnet gar nicht (passiert, wenn endTime unter
# der schon vorhandenen Zeit liegt).
set +e
source /usr/lib/openfoam/openfoam2406/etc/bashrc >/dev/null 2>&1
set -e

HIER="$(cd "$(dirname "$0")" && pwd)"
NAME="${1:?Name fehlt}"
ITER="${2:-800}"
AUSDRUCK="${3:-}"
ZIEL="$HIER/lauf_$NAME"

pkill -f simpleFoam 2>/dev/null || true
sleep 2

rm -rf "$ZIEL"
mkdir -p "$ZIEL"
cp -r "$HIER/lauf/0" "$HIER/lauf/constant" "$HIER/lauf/system" "$ZIEL/"
cd "$ZIEL"

sed -i "s/startFrom       latestTime;/startFrom       startTime;/" system/controlDict
sed -i "s/endTime   3000;/endTime   $ITER;/" system/controlDict
sed -i "s/writeInterval 500;/writeInterval $ITER;/" system/controlDict
[ -n "$AUSDRUCK" ] && sed -i "$AUSDRUCK" constant/MRFProperties

echo "MRFProperties:"
grep -E 'cellZone|nonRotating|omega' constant/MRFProperties | sed 's/^/  /'
echo "controlDict: endTime $(grep -oP 'endTime\s+\K[0-9]+' system/controlDict)"

decomposePar -force > log.decomposePar 2>&1
mpirun -np 12 simpleFoam -parallel > log.simpleFoam 2>&1
reconstructPar -latestTime > log.reconstructPar 2>&1

LETZT=$(grep '^Time = ' log.simpleFoam | tail -1)
echo "fertig bei $LETZT"
ls -d [0-9]* | tr '\n' ' '; echo
