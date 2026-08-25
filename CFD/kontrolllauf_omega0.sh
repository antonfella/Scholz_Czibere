#!/bin/bash
#
# Kontrolllauf mit omega = 0.
#
# Anlass: die Totaldruckhoehe steigt zwischen z = 2,300 und 2,600 um 1,74 m --
# stromauf der Vorderkante, in einem Kanal konstanten Querschnitts. Dort darf
# keine Arbeit zugefuehrt werden. Gleichzeitig waechst r*c_theta von exakt
# 2,2399 am Eintritt auf 2,97 bei z = 2,30.
#
# Der Test trennt zwei Moeglichkeiten:
#   omega = 0 und der Drall bleibt konstant  -> die MRF-Aufsetzung erzeugt ihn
#   omega = 0 und der Drall waechst trotzdem -> Netz, AMI oder Randbedingung
set +e
source /usr/lib/openfoam/openfoam2406/etc/bashrc >/dev/null 2>&1
set -e

HIER="$(cd "$(dirname "$0")" && pwd)"
cd "$HIER"

pkill -f simpleFoam 2>/dev/null || true
sleep 3

rm -rf lauf_omega0
cp -r lauf lauf_omega0
cd lauf_omega0
rm -rf processor* log.* postProcessing dynamicCode
for d in [1-9]*; do [ -d "$d" ] && rm -rf "$d"; done

sed -i 's/    omega               20.944;/    omega               0.0;/' constant/MRFProperties
sed -i 's/endTime   3000;/endTime   400;/' system/controlDict
sed -i 's/writeInterval 500;/writeInterval 200;/' system/controlDict
echo "MRF:"; grep -E 'omega|cellZone|nonRotating' constant/MRFProperties | sed 's/^/  /'

decomposePar -force > log.decomposePar 2>&1
mpirun -np 12 simpleFoam -parallel > log.simpleFoam 2>&1
reconstructPar -latestTime > /dev/null 2>&1
echo "fertig bei $(grep '^Time = ' log.simpleFoam | tail -1)"
