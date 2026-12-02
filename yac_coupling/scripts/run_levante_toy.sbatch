#!/bin/bash
#SBATCH --job-name=schism-yac-toy
#SBATCH --account=YOUR_ACCOUNT
#SBATCH --partition=compute
#SBATCH --nodes=1
#SBATCH --ntasks=16
#SBATCH --time=00:20:00
#SBATCH --output=schism_yac_toy.%j.log
#
# SCHISM coupled to the toy atmosphere on Levante: the first test on the
# machine, before ICON is involved. UNTESTED.
#   1. source scripts/env_levante.sh; scripts/build_yac_levante.sh        (once)
#   2. scripts/build_schism_yac.sh $BUILD yac_coupling/cmake/SCHISM.local.levante.yac.gcc
#   3. scripts/build_toy.sh $BUILD/toy
#   4. python3 testcase/make_dummy_case.py $CASE --nws 4 --rnday 0.125   (any machine)
#   5. sbatch -A <account> scripts/run_levante_toy.sbatch
# Variables to set (or export before sbatch): BUILD, CASE.
set -euo pipefail
: "${BUILD:?build directory of SCHISM (with bin/) and toy/}"
: "${CASE:?case directory made by make_dummy_case.py}"
SCHISM_ROOT=${SCHISM_ROOT:-$HOME/schism}
source "$SCHISM_ROOT/yac_coupling/scripts/env_levante.sh"

PSCHISM=$(ls "$BUILD"/bin/pschism_*YAC* | head -1)
TOY=$BUILD/toy/toy_atmosphere
START=${START:-2019-07-01T09:00:00}
SECONDS_RUN=${SECONDS_RUN:-10800}
SCRIBES=5                  # at least the number of output variable groups of param.nml
N_SCHISM=$((8 + SCRIBES))  # 8 compute ranks + scribes
N_TOY=2

cd "$CASE"
mkdir -p outputs
cp "$SCHISM_ROOT/yac_coupling/config/coupling_schism_icon.yaml" coupling.yaml

# MPMD: SCHISM first, the atmosphere after it. The MPI handshake of YAC pairs
# them by name, not by order.
cat > multiprog.conf <<CONF
0-$((N_SCHISM - 1)) $PSCHISM $SCRIBES
$N_SCHISM-$((N_SCHISM + N_TOY - 1)) $TOY --start $START --seconds $SECONDS_RUN
CONF
srun -n $((N_SCHISM + N_TOY)) --kill-on-bad-exit=1 --multi-prog multiprog.conf

python3 "$SCHISM_ROOT/yac_coupling/tests/check_fields.py" "$CASE" --start "$START"
