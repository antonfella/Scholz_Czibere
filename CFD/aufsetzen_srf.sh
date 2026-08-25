#!/bin/bash
#
# Loeserfall MHN-1680 als SRF (mitrotierendes Bezugssystem).
#
#   ./aufsetzen_srf.sh [NETZFALL] [ZIEL]
#
# Warum SRF statt MRF
# -------------------
# MRF bettet eine rotierende Zone in ein ruhendes Gebiet ein. Hier rotiert das
# GANZE Gebiet, es gibt also gar keine ruhende Umgebung -- und die Aufsetzung
# hat sich in beiden getesteten Varianten als unbrauchbar erwiesen:
#   nonRotatingPatches (shroud inlet outlet): laeuft, erzeugt aber stromauf der
#       Vorderkante Arbeit aus dem Nichts (Totaldruckhoehe steigt zwischen
#       z = 2,300 und 2,600 um 1,74 m; mit omega = 0 faellt sie dort um 0,34 m,
#       wie es sein muss).
#   nonRotatingPatches (shroud): divergiert.
# SRFSimpleFoam loest dagegen direkt im mitrotierenden System, Loesungsvariable
# ist die RELATIVGESCHWINDIGKEIT Urel. Damit entfaellt die Wechselwirkung
# zwischen MRF und den cyclicAMI-Raendern.
#
# Randbedingungen im Relativsystem:
#   Eintritt      Urel = U_abs - omega x r, mit U_abs = Freiwirbel (codiert)
#   Schaufel/Nabe/Nabenkonus noSlip -- sie ruhen im mitrotierenden System
#   Kranz/Saugrohr SRFVelocity mit inletValue (0 0 0), relative no
#                 -> absolut ruhend, im Relativsystem also -omega x r
#   per1/per2     cyclicAMI
#
# Auswertung: U_abs = Urel + omega x r. Die Skripte rechnen das um.
set +e
BRC=""
for k in /usr/lib/openfoam/openfoam2*/etc/bashrc /opt/openfoam2*/etc/bashrc; do
    [ -f "$k" ] && BRC="$k"
done
source "$BRC"
set -e

HIER="$(cd "$(dirname "$0")" && pwd)"
NETZ="${1:-$HIER/cfmesh}"
ZIEL="${2:-$HIER/lauf_srf}"

[ -d "$NETZ/constant/polyMesh" ] || { echo "FEHLER: kein Netz in $NETZ"; exit 1; }

# KEIN pkill hier: `pkill -f SRFSimpleFoam` trifft auch die eigene
# Aufrufzeile, wenn Aufsetzen und Rechnen in einem Kommando stehen -- das
# Skript bringt sich dann selbst um (Exit 15).
rm -rf "$ZIEL"
mkdir -p "$ZIEL/system" "$ZIEL/constant" "$ZIEL/0"
cp -r "$NETZ/constant/polyMesh" "$ZIEL/constant/"
cd "$ZIEL"

cat > constant/transportProperties <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object transportProperties; }
transportModel  Newtonian;
nu              1.31e-06;
EOF

cat > constant/turbulenceProperties <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object turbulenceProperties; }
simulationType  RAS;
RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
EOF

# 200 min-1 = 20,944 1/s um +z
cat > constant/SRFProperties <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object SRFProperties; }
SRFModel        rpm;
origin          (0 0 0);
axis            (0 0 1);
rpmCoeffs { rpm 200; }
EOF

# Urel am Eintritt: absolutes Freiwirbelprofil minus Fuehrungsgeschwindigkeit.
#   U_abs = ( -ct*y/r ,  ct*x/r , c_m )   mit ct = 2,2399/r
#   omega x r = ( -w*y , w*x , 0 )
#   Urel = ( y*(w - 2,2399/r^2) , x*(2,2399/r^2 - w) , c_m )
cat > 0/Urel <<'EOF'
FoamFile { version 2.0; format ascii; class volVectorField; object Urel; }
dimensions      [0 1 -1 0 0 0 0];
internalField   uniform (0 0 6.788);

boundaryField
{
    inlet
    {
        type            codedFixedValue;
        value           uniform (0 0 6.788);
        name            freiwirbel_relativ;
        code
        #{
            const scalar w  = 20.944;
            const scalar rcu = 2.2399;
            const scalar cm = 6.788;
            const fvPatch& pp = patch();
            const vectorField& cf = pp.Cf();
            vectorField v(pp.size(), Zero);
            forAll(cf, i)
            {
                const scalar x = cf[i].x();
                const scalar y = cf[i].y();
                const scalar r2 = Foam::max(x*x + y*y, SMALL);
                const scalar a = rcu/r2;          // = c_theta / r
                v[i] = vector(y*(w - a), x*(a - w), cm);
            }
            operator==(v);
        #};
    }
    outlet  { type pressureInletOutletVelocity; value uniform (0 0 6.788); }

    // rotieren mit -- im Relativsystem in Ruhe
    "(blade|hub.*)" { type noSlip; }

    // steht im Absolutsystem still -> im Relativsystem -omega x r
    "(shroud.*|draft.*)"
    {
        type SRFVelocity; inletValue uniform (0 0 0); relative no;
        value uniform (0 0 0);
    }

    "per.*" { type cyclicAMI; }
}
EOF

cat > 0/p <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object p; }
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet   { type zeroGradient; }
    outlet  { type fixedValue; value uniform 0; }
    "(blade|hub.*|shroud.*|draft.*)" { type zeroGradient; }
    "per.*" { type cyclicAMI; }
}
EOF

cat > 0/k <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object k; }
dimensions      [0 2 -2 0 0 0 0];
internalField   uniform 0.0864;
boundaryField
{
    inlet   { type fixedValue; value uniform 0.0864; }
    outlet  { type inletOutlet; inletValue uniform 0.0864; value uniform 0.0864; }
    "(blade|hub.*|shroud.*|draft.*)" { type kqRWallFunction; value uniform 0.0864; }
    "per.*" { type cyclicAMI; }
}
EOF

cat > 0/omega <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object omega; }
dimensions      [0 0 -1 0 0 0 0];
internalField   uniform 8.3;
boundaryField
{
    inlet   { type fixedValue; value uniform 8.3; }
    outlet  { type inletOutlet; inletValue uniform 8.3; value uniform 8.3; }
    "(blade|hub.*|shroud.*|draft.*)" { type omegaWallFunction; value uniform 8.3; }
    "per.*" { type cyclicAMI; }
}
EOF

cat > 0/nut <<'EOF'
FoamFile { version 2.0; format ascii; class volScalarField; object nut; }
dimensions      [0 2 -1 0 0 0 0];
internalField   uniform 0;
boundaryField
{
    inlet   { type calculated; value uniform 0; }
    outlet  { type calculated; value uniform 0; }
    "(blade|hub.*|shroud.*|draft.*)" { type nutkWallFunction; value uniform 0; }
    "per.*" { type cyclicAMI; }
}
EOF

cat > system/controlDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object controlDict; }
application     SRFSimpleFoam;
startFrom       startTime;    startTime 0;
stopAt          endTime;      endTime   2000;
deltaT          1;
writeControl    timeStep;     writeInterval 500;
purgeWrite      2;
writeFormat     binary;       writePrecision 8;
writeCompression off;
timeFormat      general;      timePrecision 6;
runTimeModifiable true;

functions
{
    kraefte
    {
        type            forces;
        libs            ("libforces.so");
        writeControl    timeStep;   writeInterval 20;
        patches         (blade);
        rho             rhoInf;     rhoInf 1000;
        CofR            (0 0 0);
        U               Urel;
    }
    // Gesamtmoment aller mit der Welle rotierenden Waende. Das bisherige
    // Objekt "kraefte" bleibt fuer den Vergleich mit den reinen
    // Schaufelmomenten der Basisrechnung erhalten.
    kraefte_rotor
    {
        type            forces;
        libs            ("libforces.so");
        writeControl    timeStep;   writeInterval 20;
        patches         ("(blade|hub.*)");
        rho             rhoInf;     rhoInf 1000;
        CofR            (0 0 0);
        U               Urel;
    }
}
EOF

cat > system/fvSchemes <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSchemes; }
ddtSchemes      { default steadyState; }
gradSchemes     { default cellLimited Gauss linear 1; }
divSchemes
{
    default         none;
    div(phi,Urel)   bounded Gauss linearUpwind grad(Urel);
    div(phi,k)      bounded Gauss limitedLinear 1;
    div(phi,omega)  bounded Gauss limitedLinear 1;
    div((nuEff*dev2(T(grad(Urel))))) Gauss linear;
}
// Das cfMesh-Netz hat Schiefe ~18 und Nichtorthogonalitaet ~84.
laplacianSchemes     { default Gauss linear limited corrected 0.33; }
interpolationSchemes { default skewCorrected linear; }
snGradSchemes        { default limited corrected 0.33; }
wallDist             { method meshWave; }
EOF

cat > system/fvSolution <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object fvSolution; }
solvers
{
    p       { solver GAMG; smoother GaussSeidel; tolerance 1e-7; relTol 0.01; }
    "(Urel|k|omega)" { solver smoothSolver; smoother symGaussSeidel;
                       tolerance 1e-8; relTol 0.05; nSweeps 2; }
}
SIMPLE
{
    nNonOrthogonalCorrectors 2;
    consistent      no;
    residualControl { p 1e-5; Urel 1e-5; "(k|omega)" 1e-5; }
}
relaxationFactors
{
    fields    { p 0.3; }
    equations { Urel 0.7; "(k|omega)" 0.7; }
}
EOF

cat > system/decomposeParDict <<'EOF'
FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }
numberOfSubdomains 12;
method scotch;
EOF

echo "SRF-Fall aufgesetzt: $ZIEL"
grep -E 'rpm|axis' constant/SRFProperties | sed 's/^/  /'
