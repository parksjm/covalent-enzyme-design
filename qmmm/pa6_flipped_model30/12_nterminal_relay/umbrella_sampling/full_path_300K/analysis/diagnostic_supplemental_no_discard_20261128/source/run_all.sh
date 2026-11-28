#!/usr/bin/bash
set -euo pipefail
cd /data/jpc/covalent-enzyme-design
DIAGNOSTIC_ROOT=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/diagnostic_supplemental_no_discard_20261128
.venv/bin/python "$DIAGNOSTIC_ROOT/source/prepare_inputs.py"
.venv/bin/python "$DIAGNOSTIC_ROOT/source/fit_variant.py" B > "$DIAGNOSTIC_ROOT/B/fit.log" 2>&1 &
B_PID=$!
.venv/bin/python "$DIAGNOSTIC_ROOT/source/fit_variant.py" C > "$DIAGNOSTIC_ROOT/C/fit.log" 2>&1 &
C_PID=$!
wait "$B_PID"
.venv/bin/python "$DIAGNOSTIC_ROOT/source/render_overlay.py"
wait "$C_PID"
.venv/bin/python "$DIAGNOSTIC_ROOT/source/render_overlay.py"
