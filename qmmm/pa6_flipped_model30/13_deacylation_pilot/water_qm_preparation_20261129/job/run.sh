#!/usr/bin/env bash
set -euo pipefail
cd /data/jpc/covalent-enzyme-design
TASK_ROOT=qmmm/pa6_flipped_model30/13_deacylation_pilot
TASK_OUT=$TASK_ROOT/water_qm_preparation_20261129
export PYTHONPATH=/data/jpc/covalent-enzyme-design/src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 COVERAGE_FILE=/tmp/deacyl_qm_water_20261129.coverage
date -u +%FT%TZ > "$TASK_OUT/job/started_utc.txt"
uv run --no-sync coverage run --append --source=nyl12_covalent.deacylation_qm_water scripts/prepare_deacylation_qm_water.py --audit "$TASK_ROOT/endpoint_water_audit.json" --trajectory "$TASK_ROOT/hydration_reconnaissance/extend_17/trajectory.nc" --frame 84 --water-residue 23286 --output "$TASK_OUT/model01_native90p2ps" > "$TASK_OUT/job/prepare.log" 2>&1
uv run --no-sync coverage report --include='*/deacylation_qm_water.py' > "$TASK_OUT/job/coverage.txt"
date -u +%FT%TZ > "$TASK_OUT/job/ended_utc.txt"
