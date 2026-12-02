#!/usr/bin/env bash
# Local tests of the SCHISM-YAC coupling on a workstation (no ICON needed).
#
#   1. toy atmosphere, SCHISM on 1, 4 and 7 compute ranks (+5 scribes)
#   2. mock ICON: the real ComIn plugin (Python, YAC 3.20 bindings) with ICON-style
#      variables, against SCHISM
#   3. the two give identical results
# Each run is checked against the analytic atmosphere (check_fields.py).
#
# Prerequisites (see ../README.md):  source scripts/env_workstation.sh
#   $PSCHISM       the SCHISM executable built with USE_YAC (+ PREC_EVAP)
#   $TOY           toy_atmosphere (scripts/build_toy.sh)
#   $YAC_PY        directory with the YAC 3.20 Python bindings (for test 2)
#   $PYTHON        Python with numpy, mpi4py, netCDF4 (for test 2)
# Optional: WORK (default $SCHISM_BUILD_ROOT/local_tests), START (date-time).
set -euo pipefail

here=$(cd "$(dirname "$0")/.." && pwd)
: "${WORK:=${SCHISM_BUILD_ROOT:?}/local_tests}"
: "${START:=2019-07-01T09:00:00}"
: "${PYTHON:=python3}"
: "${PSCHISM:?set PSCHISM}"
: "${TOY:?set TOY}"
SECONDS_RUN=10800
SCRIBES=5
mpi="mpirun --oversubscribe"
mkdir -p "$WORK"

make_case() {   # name
  local d="$WORK/$1"
  mkdir -p "$d"
  "$PYTHON" "$here/testcase/make_dummy_case.py" "$d" --nws 4 --rnday 0.125 --start "$START" > /dev/null
  cp "$here/config/coupling_schism_icon.yaml" "$d/coupling.yaml"
  echo "$d"
}

check() {  # case_dir
  "$PYTHON" "$here/tests/check_fields.py" "$1" --start "$START"
}

status=0
for n in 1 4 7; do
  d=$(make_case "toy_c$n")
  echo "=== toy atmosphere (2 ranks) + SCHISM on $n compute ranks"
  (cd "$d"; timeout 300 $mpi -np $((n + SCRIBES)) "$PSCHISM" $SCRIBES : -np 2 "$TOY" \
      --start "$START" --seconds $SECONDS_RUN > run.log 2>&1) || { echo "run failed, see $d/run.log"; status=1; continue; }
  check "$d" | tail -1 | sed "s/^/    /" || status=1
done

if [ -n "${YAC_PY:-}" ]; then
  d=$(make_case "mock_icon")
  echo "=== mock ICON with the ComIn plugin (2 ranks) + SCHISM (4 compute ranks)"
  (cd "$d"; PYTHONPATH="$YAC_PY" timeout 300 $mpi -x PYTHONPATH -x LD_LIBRARY_PATH \
      -np $((4 + SCRIBES)) "$PSCHISM" $SCRIBES : -np 2 "$PYTHON" "$here/tests/mock_icon/mock_icon.py" \
      --start "$START" --seconds $SECONDS_RUN --nranks 2 > run.log 2>&1) \
      || { echo "run failed, see $d/run.log"; status=1; }
  check "$d" | tail -1 | sed "s/^/    /" || status=1
  grep -h "mock_icon\] rank" "$d/run.log" | sed "s/^/    /"

  echo "=== toy atmosphere and the plugin give the same SCHISM forcing"
  "$PYTHON" - "$WORK/toy_c4" "$d" <<'EOF' || status=1
import sys, netCDF4 as nc, numpy as np
a = nc.Dataset(sys.argv[1] + "/outputs/out2d_1.nc"); b = nc.Dataset(sys.argv[2] + "/outputs/out2d_1.nc")
worst = max(np.abs(a[v][:] - b[v][:]).max() for v in
            ("windSpeedX", "windSpeedY", "airPressure", "airTemperature", "specificHumidity",
             "solarRadiation", "downwardLongwave", "totalHeat"))
print(f"    max |difference| of the forcing fields and total heat flux: {worst:g}")
sys.exit(0 if worst == 0 else 1)
EOF
else
  echo "(YAC_PY not set: mock-ICON/plugin test skipped)"
fi

[ $status -eq 0 ] && echo "ALL LOCAL TESTS PASSED" || echo "SOME LOCAL TESTS FAILED"
exit $status
