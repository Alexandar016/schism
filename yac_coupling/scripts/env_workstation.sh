# Environment of the local Ubuntu workstation (source it, do not execute it).
# YAC 3.20 = the version bundled with ICON; YAXT 0.11.5.
export YAC_ROOT=${YAC_ROOT:-/home/alex/Wrkdir/Climate-Models/yac-3.20-local/install}
export YAXT_ROOT=${YAXT_ROOT:-/home/alex/Wrkdir/Climate-Models/yac-yaxt-v3.14/yaxt}
export PKG_CONFIG_PATH=$YAC_ROOT/lib/pkgconfig:$YAXT_ROOT/lib/pkgconfig:$PKG_CONFIG_PATH
export LD_LIBRARY_PATH=$YAXT_ROOT/lib:/usr/local/lib:$LD_LIBRARY_PATH
export SCHISM_YAC_ROOT=/home/alex/Wrkdir/Climate-Models/schism
export SCHISM_BUILD_ROOT=/home/alex/Wrkdir/Climate-Models/schism-build
