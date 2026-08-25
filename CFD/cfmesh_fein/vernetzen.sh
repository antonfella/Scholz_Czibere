#!/bin/bash
#
# MHN-1680 mit cfMesh vernetzen (ESI-OpenFOAM, cartesianMesh).
#
#   wsl -d Ubuntu-24.04
#   cd /mnt/c/Users/Mr.X/Documents/GitHub/Scholz_Czibere/CFD/cfmesh
#   ./vernetzen.sh [ANZAHL_KERNE]
#
# Warum cfMesh und nicht snappyHexMesh: dessen Grenzschichteinbettung stuetzt
# sich auf die Medialachse und verliert in diesem Ringkanal die Lagen an Nabe
# und Kranz (0,15 bzw. 0,25 von 6). Der Ausweg `displacementMotionSolver`
# existiert in OpenFOAM 13 von openfoam.org nicht. cfMesh baut die Lagen mit
# einem anderen Verfahren ein.
#
# Die Geometrie liegt in mm; erst nach dem Vernetzen auf Meter skaliert.

KERNE=${1:-12}
HIER="$(cd "$(dirname "$0")" && pwd)"
STL="$HIER/../../Referenz/_mhn/_stl/MHN1680.stl"

# --- OpenFOAM-Umgebung finden ---------------------------------------------
set +e
BRC=""
for k in /usr/lib/openfoam/openfoam*/etc/bashrc /opt/openfoam2*/etc/bashrc; do
    [ -f "$k" ] && BRC="$k"
done
[ -n "$BRC" ] && source "$BRC"
set -e

if ! command -v cartesianMesh >/dev/null 2>&1; then
    echo "FEHLER: cartesianMesh nicht im PATH."
    echo "        ESI-OpenFOAM installieren:"
    echo "        curl -s https://dl.openfoam.com/add-debian-repo.sh | sudo bash"
    echo "        sudo apt-get install -y openfoam2506-default"
    exit 1
fi
echo "OpenFOAM: $BRC   ($WM_PROJECT_VERSION)"

[ -f "$STL" ] || { echo "FEHLER: $STL fehlt -- erst als_stl.py laufen lassen"; exit 1; }

cd "$HIER"
rm -rf constant/polyMesh processor* log.* MHN1680.fms 2>/dev/null || true
mkdir -p system constant

cat > system/controlDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     simpleFoam;
startFrom       startTime;   startTime 0;
stopAt          endTime;     endTime   1;
deltaT          1;
writeControl    timeStep;    writeInterval 1;
writeFormat     binary;      writePrecision 8;
runTimeModifiable true;
EOF
cat > system/fvSchemes <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss linear corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
EOF
cat > system/fvSolution <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers {}
EOF

# --- 1. Flaechen einlesen, Featurekanten extrahieren ----------------------
# Die Solid-Namen der STL werden zu Patchnamen. Der Kantenwinkel muss die
# beiden 90-Grad-Ecken der stumpfen Hinterkante und die Schnittkanten
# Schaufel/Nabe bzw. Schaufel/Kranz erfassen, ohne die runde Nase zu zerlegen.
echo "== surfaceFeatureEdges =="
surfaceFeatureEdges -angle 45 "$STL" MHN1680.fms > log.surfaceFeatureEdges 2>&1
tail -3 log.surfaceFeatureEdges

# --- 2. Vernetzen ---------------------------------------------------------
echo "== cartesianMesh ($KERNE Kerne) =="
export OMP_NUM_THREADS=$KERNE
cartesianMesh > log.cartesianMesh 2>&1
grep -E -i "cells|Finished|layer" log.cartesianMesh | tail -12 || true

# cfMesh-eigene Nachbesserung. Die Lageneinbettung hinterlaesst an
# Schaufelwurzel und Hinterkantenecken Zellen mit negativem Volumen;
# improveMeshQuality zieht sie zurecht.
echo "== improveMeshQuality =="
improveMeshQuality > log.improveMeshQuality 2>&1 || true
grep -E -i "negative|inverted|quality|Finished" log.improveMeshQuality | tail -8 || true

# --- 3. mm -> m -----------------------------------------------------------
# ESI und Foundation haben unterschiedliche Aufrufe:
#   ESI:        transformPoints -scale '(0.001 0.001 0.001)'
#   Foundation: transformPoints  'scale=(0.001 0.001 0.001)'
echo "== transformPoints: mm -> m =="
transformPoints -scale '(0.001 0.001 0.001)' > log.transformPoints 2>&1 || \
    transformPoints "scale=(0.001 0.001 0.001)" > log.transformPoints 2>&1
grep -q "^End" log.transformPoints || { echo "FEHLER bei transformPoints"; tail -5 log.transformPoints; exit 1; }

# --- 4. periodische Raender auf cyclicAMI --------------------------------
# createPatch aendert den Typ eines vorhandenen Patches nicht; der Typ wird
# direkt in constant/polyMesh/boundary gesetzt.
echo "== per1/per2 -> cyclicAMI =="
B=constant/polyMesh/boundary
cp "$B" "${B}.vor_ami"
for paar in "per1 per2" "per2 per1"; do
    set -- $paar
    foamDictionary "$B" -entry "entry0/$1/type"           -set cyclicAMI  > /dev/null
    foamDictionary "$B" -entry "entry0/$1/neighbourPatch" -set "$2"       > /dev/null
    foamDictionary "$B" -entry "entry0/$1/transform"      -set rotational > /dev/null
    foamDictionary "$B" -entry "entry0/$1/rotationAxis"   -set "(0 0 1)"  > /dev/null
    foamDictionary "$B" -entry "entry0/$1/rotationCentre" -set "(0 0 0)"  > /dev/null
    foamDictionary "$B" -entry "entry0/$1/inGroups"       -set "1(cyclicAMI)" > /dev/null
done

# --- 5. Abnahme -----------------------------------------------------------
echo "== checkMesh =="
checkMesh -allGeometry -allTopology > log.checkMesh 2>&1 || true

echo
echo "---------------- Ergebnis ----------------"
sed -n '/Mesh stats/,/^$/p' log.checkMesh
echo "--- Patches ---"
awk '/^ *patch *[0-9]/{print} /Boundary definition/{next}' log.checkMesh | head -12
echo "--- Geometrie ---"
awk '/Checking geometry/,0' log.checkMesh | \
    grep -E "Overall domain|Max aspect|non-orthogonality|Max skewness|\*\*\*|Mesh OK|Failed"
echo
echo "--- Grenzschichtlagen (aus dem cfMesh-Log) ---"
grep -i -A8 "boundary layer" log.cartesianMesh | tail -20 || echo "  (keine Angabe im Log)"
