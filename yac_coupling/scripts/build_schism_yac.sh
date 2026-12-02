#!/usr/bin/env bash
# Configure and build SCHISM with USE_YAC (and PREC_EVAP).
# Usage: build_schism_yac.sh BUILD_DIR SYSTEM_CMAKE_FILE [extra cmake args]
# SYSTEM_CMAKE_FILE: e.g. ../cmake/SCHISM.local.workstation.gcc
# Source the environment script of the machine first (YAC_ROOT, PKG_CONFIG_PATH).
set -euo pipefail
build=$1; system=$2; shift 2
src=$(cd "$(dirname "$0")/../.." && pwd)
mkdir -p "$build"; cd "$build"
cmake -C "$src/cmake/SCHISM.local.build" -C "$(cd "$(dirname "$system")" && pwd)/$(basename "$system")" \
      -DUSE_YAC=ON -DPREC_EVAP=ON "$@" "$src/src" 2>&1 | tee cmake.log | tail -5
make -j"$(nproc)" pschism 2>&1 | tee make.log | tail -5
ls bin/
