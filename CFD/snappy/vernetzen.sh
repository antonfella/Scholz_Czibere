#!/bin/bash
#
# MHN-1680 mit snappyHexMesh vernetzen (OpenFOAM 13, openfoam.org).
#
#   wsl -d Ubuntu-24.04
#   cd /mnt/c/Users/Mr.X/Documents/GitHub/Scholz_Czibere/CFD/snappy
#   ./vernetzen.sh [ANZAHL_KERNE]
#
KERNE=${1:-12}
HIER="$(cd "$(dirname "$0")" && pwd)"
STL="$HIER/../../Referenz/_mhn/_stl/patches"

# OpenFOAM 13 zuerst laden -- sein bashrc verunglueckt unter `set -e` mit
# "pop_var_context: head of shell_variables not a function context".
# Das ist harmlos, deshalb erst danach auf Fehlerabbruch schalten.
set +e
source /opt/openfoam13/etc/bashrc
set -e

command -v blockMesh >/dev/null || { echo "FEHLER: OpenFOAM nicht im PATH"; exit 1; }

cd "$HIER"
rm -rf constant/polyMesh processor* [0-9]* log.* 2>/dev/null || true
mkdir -p constant/geometry constant/triSurface

for p in blade hub shroud inlet outlet per1 per2; do
    cp "$STL/$p.stl" constant/geometry/
    cp "$STL/$p.stl" constant/triSurface/
done

echo "== blockMesh =="
blockMesh > log.blockMesh 2>&1
tail -3 log.blockMesh

# Featurekanten der Schaufel: die stumpfe Hinterkante und die Nasenrundung
# muessen erhalten bleiben, sonst rundet snappy sie weg.
echo "== surfaceFeatures =="
cat > system/surfaceFeaturesDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object surfaceFeaturesDict; }
surfaces ("blade.stl");
includedAngle 150;
subsetFeatures { nonManifoldEdges no; openEdges yes; }
writeObj yes;
EOF
surfaceFeatures > log.surfaceFeatures 2>&1 || \
    surfaceFeatureExtract > log.surfaceFeatures 2>&1
ls constant/extendedFeatureEdgeMesh/ 2>/dev/null || true

echo "== decomposePar =="
cat > system/decomposeParDict <<EOF
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains $KERNE;
method scotch;
EOF
decomposePar > log.decomposePar 2>&1

echo "== snappyHexMesh (parallel, $KERNE Kerne) =="
mpirun -np "$KERNE" snappyHexMesh -overwrite -parallel > log.snappyHexMesh 2>&1
grep -E "Layer mesh|Finished meshing|cells:" log.snappyHexMesh | tail -5 || true

# ERREICHTE Lagen ausgeben, nicht die bestellten. Ohne diese Tabelle sieht ein
# Netz mit 1,2 statt 8 Lagen in checkMesh voellig unauffaellig aus -- die
# Wandaufloesung fehlt trotzdem komplett.
echo
echo "-- tatsaechlich eingebaute Grenzschichtlagen --"
awk '/patch +faces +layers +overall thickness/{f=1} f{print} f&&/^shroud/{exit}' \
    log.snappyHexMesh || echo "  (Tabelle nicht gefunden)"
echo

# reconstructParMesh ist in OpenFOAM 13 abgeschafft und tut NICHTS -- es gibt
# nur einen Hinweistext aus. Wer danach processor* loescht, verliert das Netz
# und prueft anschliessend das Hintergrundgitter. reconstructPar rekonstruiert
# das Gitter selbst, wenn es sich geaendert hat.
echo "== reconstructPar =="
reconstructPar -constant > log.reconstructPar 2>&1 || \
    reconstructPar > log.reconstructPar 2>&1

# Erst pruefen, dann loeschen: die Zellzahl in constant/polyMesh muss der des
# gesnappten Netzes entsprechen, nicht der des Hintergrundgitters.
# Die Zellzahl steht im FoamFile-Kopf im Feld `note` -- auch bei binaerem
# Format ist der Kopf Text. foamDictionary kommt an `note` nicht heran.
ZELLEN=$(head -c 2000 constant/polyMesh/owner | grep -a -oP 'nCells:\K[0-9]+' || echo 0)
ZELLEN=${ZELLEN:-0}
echo "  Zellen in constant/polyMesh: $ZELLEN"
if [ "$ZELLEN" -lt 400000 ] || [ "$ZELLEN" -gt 900000 ]; then
    echo "FEHLER: Zellzahl $ZELLEN passt nicht zum gesnappten Netz."
    echo "        processor* bleibt stehen. Nicht weitermachen."
    exit 1
fi
rm -rf processor*

# --- Rest: mm -> m, periodische Raender, Abnahme --------------------------
# createPatch taugt in OpenFOAM 13 nicht zum Aendern eines vorhandenen
# Patchtyps ("type will remain the same"). Das erledigt periodisch_koppeln.sh
# direkt in constant/polyMesh/boundary.
echo "== transformPoints: mm -> m =="
transformPoints "scale=(0.001 0.001 0.001)" > log.transformPoints 2>&1

"$HIER/periodisch_koppeln.sh"
