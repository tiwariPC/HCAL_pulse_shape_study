#!/usr/bin/env bash
# Run this from within a cmsenv shell:
#   cd /afs/cern.ch/work/p/ptiwari/public/hcal/CMSSW_15_1_0
#   cmsenv
#   bash src/pulse_shape_fitting/dump_shape206_run.sh

set -e
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
OUT="$SCRIPT_DIR/outputs/shape206_cmssw.py"

RELEASE_BASE="${CMSSW_RELEASE_BASE:-$CMSSW_BASE}"
ARCH="${SCRAM_ARCH:-el9_amd64_gcc12}"

INCLUDE_FLAGS="-I${RELEASE_BASE}/src -I${CMSSW_BASE}/src"
LIB_FLAGS="-L${RELEASE_BASE}/lib/${ARCH} -lSimCalorimetryHcalSimAlgos -lCalibCalorimetryHcalAlgos"
RPATH="-Wl,-rpath,${RELEASE_BASE}/lib/${ARCH}"
ROOT_FLAGS="$(root-config --cflags --libs)"

TMP=$(mktemp -d)
echo "Compiling dump_shape206.cc ..."
g++ -O2 -std=c++17 \
    $INCLUDE_FLAGS \
    "$SCRIPT_DIR/dump_shape206.cc" \
    $LIB_FLAGS $RPATH $ROOT_FLAGS \
    -o "$TMP/dump_shape206"

echo "Running ..."
"$TMP/dump_shape206" > "$OUT"
echo "Written to $OUT"
rm -rf "$TMP"
