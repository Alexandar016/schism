# Environment for building and running the SCHISM-YAC coupling on DKRZ Levante
# (source it, do not execute it).  UNTESTED: written from YAC's Levante build
# instructions (doc/src/configuration.dox), ICON's config/dkrz/levante.gcc and
# the NatESM C-CWatM setup/env.sh; check module names with `module avail`.
#
# Toolchain: gcc 11.2.0 + OpenMPI 4.1.2, the same as ICON's levante.gcc build
# (a coupled run needs the same MPI library in all executables).

module purge
module load gcc/11.2.0-gcc-11.2.0 openmpi/4.1.2-gcc-11.2.0 git cmake
module load netcdf-c/4.8.1-openmpi-4.1.2-gcc-11.2.0 \
            netcdf-fortran/4.5.3-openmpi-4.1.2-gcc-11.2.0 \
            hdf5/1.12.1-openmpi-4.1.2-gcc-11.2.0 \
            intel-oneapi-mkl/2022.0.1-gcc-11.2.0

# --- paths: override before sourcing ---------------------------------------
# SCHISM with the coupling layer (this repository)
: "${SCHISM_ROOT:=/work/${ACCOUNT_GROUP:-k20200}/${USER}/schism}"
# ICON checkout: its externals/yac and externals/yaxt are the YAC to use
# (the same version as in the ICON executable it is coupled to)
: "${ICON_ROOT:=/work/${ACCOUNT_GROUP:-k20200}/${USER}/icon}"
# where YAXT and YAC for SCHISM are installed (scripts/build_yac_levante.sh)
: "${COUPLING_PREFIX:=/work/${ACCOUNT_GROUP:-k20200}/${USER}/schism-yac-deps}"
export SCHISM_ROOT ICON_ROOT COUPLING_PREFIX
export YAXT_ROOT=$COUPLING_PREFIX/yaxt
export YAC_ROOT=$COUPLING_PREFIX/yac

# spack packages YAC's configure needs (as in YAC's Levante instructions)
export LIBFYAML_ROOT=/sw/spack-levante/libfyaml-0.7.12-fvbhgo
export NETCDF_C_ROOT=/sw/spack-levante/netcdf-c-4.8.1-6qheqr

export PKG_CONFIG_PATH=$YAC_ROOT/lib/pkgconfig:$YAXT_ROOT/lib/pkgconfig:${PKG_CONFIG_PATH:-}
export MPIF90=mpif90 MPICC=mpicc

# libstdc++ of gcc 11.2 first (pnetcdf in the spack netcdf needs it)
GCC_LIBDIR="$(dirname "$(gcc -print-file-name=libstdc++.so.6)")"
export LD_LIBRARY_PATH="${GCC_LIBDIR}${LD_LIBRARY_PATH:+:${LD_LIBRARY_PATH}}"
unset GCC_LIBDIR
