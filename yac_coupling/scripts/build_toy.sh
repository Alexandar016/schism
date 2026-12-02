#!/usr/bin/env bash
# Build the toy atmosphere (stand-in for ICON + plugin). Source the environment
# script first (PKG_CONFIG_PATH must find YAC).
# Usage: build_toy.sh OUTDIR
set -euo pipefail
here=$(cd "$(dirname "$0")/.." && pwd)
out=${1:-$PWD}
mkdir -p "$out"; cd "$out"
mpif90 -cpp -O1 -g -fimplicit-none $(pkg-config --cflags yac-mci) \
  "$here/toy_atmosphere/toy_atmosphere.F90" -o toy_atmosphere \
  $(pkg-config --static --libs yac-mci)
echo "built $out/toy_atmosphere"
