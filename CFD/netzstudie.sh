#!/bin/bash
#
# R3 -- Netzstudie. Drei Stufen mit Verhaeltnis 4/3 in der Zellweite:
#
#   grob    maxCellSize 32 mm, Schaufel  8 mm, Nabe/Kranz 16 mm
#   mittel  maxCellSize 24 mm, Schaufel  6 mm, Nabe/Kranz 12 mm   (= R1)
#   fein    maxCellSize 18 mm, Schaufel 4.5 mm, Nabe/Kranz  9 mm
#
# cfMesh quantisiert auf maxCellSize/2^n -- die Werte sind entsprechend
# gewaehlt, sonst rundet es still ab (6 mm bei maxCellSize 18 wird zu 4,5).
#
#   ./netzstudie.sh grob 32 8 16
#   ./netzstudie.sh fein 18 4.5 9
#
# Danach je Stufe einen SRF-Lauf und die Auswertung.
set +e
for k in /usr/lib/openfoam/openfoam2*/etc/bashrc; do [ -f "$k" ] && source "$k"; done
set -e

HIER="$(cd "$(dirname "$0")" && pwd)"
NAME="${1:?Stufe fehlt}"
MAXZ="${2:?maxCellSize fehlt}"
BLADE="${3:?Schaufelzellweite fehlt}"
WAND="${4:?Wandzellweite fehlt}"
KERNE="${5:-12}"

NETZ="$HIER/cfmesh_$NAME"
FALL="$HIER/lauf_srf_$NAME"

# --- 1. Netz ----------------------------------------------------------------
rm -rf "$NETZ"
mkdir -p "$NETZ"
cp -r "$HIER/cfmesh/system" "$NETZ/"
cp "$HIER/cfmesh/vernetzen.sh" "$NETZ/" 2>/dev/null || true
rm -f "$NETZ"/system/meshDict.*

sed -i "s/^maxCellSize .*/maxCellSize      $MAXZ;/" "$NETZ/system/meshDict"
sed -i "s/^boundaryCellSize .*/boundaryCellSize $MAXZ;/" "$NETZ/system/meshDict"
sed -i "s/blade   { cellSize .*/blade   { cellSize $BLADE; }/" "$NETZ/system/meshDict"
sed -i "s/hub     { cellSize .*/hub     { cellSize $WAND; }/" "$NETZ/system/meshDict"
sed -i "s/shroud  { cellSize .*/shroud  { cellSize $WAND; }/" "$NETZ/system/meshDict"

echo "== Netz $NAME: max $MAXZ, Schaufel $BLADE, Wand $WAND =="
cd "$NETZ"
# Die Kopie IM Zielordner aufrufen: das Skript leitet seine Pfade aus
# `dirname $0` ab. Wer das Original in cfmesh/ aufruft, vernetzt dorthin.
chmod +x vernetzen.sh
# Ausgabe NICHT in den Fallordner: vernetzen.sh loescht dort zu Beginn log.*
# und damit die gerade angelegte Umleitungsdatei.
PROT="/tmp/vernetzen_$NAME.log"
bash ./vernetzen.sh > "$PROT" 2>&1 || {
    echo "FEHLER beim Vernetzen"; tail -20 "$PROT"; exit 1; }
cp "$PROT" log.vernetzen 2>/dev/null || true

# Zellzahl aus checkMesh, NICHT aus dem owner-Kopf: cfMesh schreibt das
# note-Feld mit nCells nicht, dort steht nur die Flaechenzahl.
ZELLEN=$(grep -oP '^\s+cells:\s+\K[0-9]+' log.checkMesh | tail -1)
echo "   ${ZELLEN:-?} Zellen"

# --- 2. Loeserfall ----------------------------------------------------------
cd "$HIER"
./aufsetzen_srf.sh "$NETZ" "$FALL" > /dev/null
cd "$FALL"
decomposePar -force > log.decomposePar 2>&1
mpirun -np "$KERNE" SRFSimpleFoam -parallel > log.SRFSimpleFoam 2>&1
reconstructPar -latestTime > log.reconstructPar 2>&1
echo "   Lauf fertig bei $(grep '^Time = ' log.SRFSimpleFoam | tail -1)"
