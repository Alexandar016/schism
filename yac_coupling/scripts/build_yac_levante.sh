#!/usr/bin/env bash
# Build YAXT and YAC (with Fortran bindings) for SCHISM on Levante, from the
# sources in ICON's externals/ (so the version is the one ICON uses; YAC 3.20).
# UNTESTED. Run it on a compute node:  salloc -p compute -A <account> -n 8 ...
# Usage: source scripts/env_levante.sh && scripts/build_yac_levante.sh
set -euo pipefail
: "${ICON_ROOT:?source env_levante.sh first}" "${COUPLING_PREFIX:?}"
work=${TMPDIR:-/tmp}/schism-yac-deps-build.$$
mkdir -p "$work/yaxt" "$work/yac" "$COUPLING_PREFIX"

echo "== YAXT"
cd "$work/yaxt"
"$ICON_ROOT/externals/yaxt/configure" CC=mpicc FC=mpif90 --prefix="$YAXT_ROOT" \
    --without-regard-for-quality --without-example-programs --without-perf-programs --with-pic
make -j8 && make install

echo "== YAC"
cd "$work/yac"
test -f "$ICON_ROOT/externals/yac/configure" || (cd "$ICON_ROOT/externals/yac" && ./autogen.sh)
"$ICON_ROOT/externals/yac/configure" CC=mpicc FC=mpif90 \
    CFLAGS="-O2 -g -Wall" FCFLAGS="-O2 -g -Wall -cpp -fimplicit-none" \
    --disable-mpi-checks --with-pic --enable-rpaths \
    --with-fyaml-root="$LIBFYAML_ROOT" --with-netcdf-root="$NETCDF_C_ROOT" \
    --with-yaxt-root="$YAXT_ROOT" \
    MKL_CFLAGS="$(pkg-config --cflags mkl-static-lp64-seq)" \
    MKL_CLIBS="$(pkg-config --libs mkl-static-lp64-seq)" \
    --prefix="$YAC_ROOT"
make -j8 && make install

echo "installed: $YAXT_ROOT $YAC_ROOT"
pkg-config --modversion yac-mci
