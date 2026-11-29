#!/usr/bin/env bash
set -euo pipefail
cd /data/jpc/covalent-enzyme-design
export PYTHONPATH=/data/jpc/covalent-enzyme-design/src OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CUDA_VISIBLE_DEVICES=''
exec nice -n 15 /home/jpc/.local/bin/uv run --no-sync python qmmm/pa6_flipped_model30/13_deacylation_pilot/water_qm_preparation_20261129/baseline_relaxation_bsd_a100_20261129_attempt01/terminal_collector/collect.py
