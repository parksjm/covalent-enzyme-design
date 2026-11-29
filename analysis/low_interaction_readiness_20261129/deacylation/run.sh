#!/usr/bin/env bash
set -euo pipefail
cd /data/jpc/covalent-enzyme-design
TASK_OUT=analysis/low_interaction_readiness_20261129/deacylation
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONPATH=/data/jpc/covalent-enzyme-design/src
date -u +%FT%TZ > "$TASK_OUT/started_utc.txt"
uv run --no-sync python "$TASK_OUT/extract_audit.py" > "$TASK_OUT/extraction.log" 2>&1
date -u +%FT%TZ > "$TASK_OUT/ended_utc.txt"
