#!/bin/bash
# Nabenkonus + konisches Saugrohr mit derselben geprueften cfMesh-Kette.
set -e
HIER="$(cd "$(dirname "$0")" && pwd)"
export CFMESH_FALL="$HIER"
export CFMESH_STL="$HIER/../../Referenz/_mhn/_stl_saugrohr/MHN1680_saugrohr.stl"
export CFMESH_FMS="MHN1680_saugrohr.fms"
exec "$HIER/../cfmesh/vernetzen.sh" "$@"
