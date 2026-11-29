#!/bin/bash
set -euo pipefail
cd /data/jpc/covalent-enzyme-design/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/boltz_lightning_quality_20261128/software/upstream
/home/jpc/.local/bin/uv add boltz==2.2.1 torch==2.11.0 rdkit==2026.3.1
.venv/bin/boltz predict --help > predict_help.txt
.venv/bin/python verify_upstream.py
