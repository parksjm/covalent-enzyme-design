#!/usr/bin/env bash
# Replay the approved true-BGP movie correction; never republish the old order.
set -euo pipefail
nyl12_repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$nyl12_repo"
if [[ $# -eq 1 && ( $1 == --help || $1 == -h ) ]]; then
    echo "Usage: $0 --output-directory NEW_ABSOLUTE_DIRECTORY"
    echo "Replay the approved 146-history true-BGP viewer; retain every frame."
    echo "Evidence is isolated in OUTPUT.evidence. Both directories must be new."
    echo "Uses frozen inputs; does not collect newer sampling or promote pointers."
    exit 0
fi
if [[ $# -ne 2 || $1 != --output-directory || $2 != /* || $2 == / ]]; then
    echo "Require --output-directory NEW_ABSOLUTE_DIRECTORY; use --help." >&2
    exit 64
fi
nyl12_replay_output=$2
while [[ $nyl12_replay_output == */ ]]; do
    nyl12_replay_output=${nyl12_replay_output%/}
done
nyl12_campaign="$nyl12_repo/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K"
nyl12_fix="$nyl12_campaign/analysis/opening_binding_diagnosis_20261129/viewer_fix"
export PYTHONPATH="$nyl12_repo/src${PYTHONPATH:+:$PYTHONPATH}"
"$nyl12_repo/.venv/bin/python" - "$nyl12_fix" a6fceefdda12ff89a40ab8748591aec259ef6fe4e78b4441e0caa2d19feac3a1 d0aa398e3303846cae64d11dade08220433045c63cce082b4519480fe3abcb41 <<'PY_VERIFY'
import hashlib
import json
import logging
from pathlib import Path
import sys

logging.basicConfig(level=logging.INFO)
base = Path(sys.argv[1])
for name, expected in (
    ("source_provenance.json", sys.argv[2]),
    ("correct_viewer_replay.py", sys.argv[3]),
):
    if hashlib.sha256((base / name).read_bytes()).hexdigest() != expected:
        raise ValueError(f"Qualified replay identity changed: {name}")
records = json.loads((base / "source_provenance.json").read_text())["source_sha256"]
if not records:
    raise ValueError("Empty qualified source inventory")
for name, expected in records.items():
    if hashlib.sha256(Path(name).read_bytes()).hexdigest() != expected:
        raise ValueError(f"Qualified dependency changed: {name}")
logging.info("Verified %d qualified source identities", len(records))
PY_VERIFY
exec uv run --offline python "$nyl12_fix/correct_viewer_replay.py" \
    --release-config "$nyl12_fix/approved_release.json" \
    --approved-config-sha256 3467a189a82f6600a484b34f31edf302bb3096ddce561ed11dbd3f60323e9453 \
    --source-bundle "$nyl12_campaign/vmd_progress/verified_relay_main100_supplement30_controls10_20261129_evening" \
    --true-frame-cache "$nyl12_campaign/analysis/latest_refresh_20261129_1800/reactive_support/frames.npz" \
    --candidate-metrics "$nyl12_campaign/analysis/opening_binding_diagnosis_20261129/movie_audit/bound_ES_reference_candidates.json" \
    --candidate-row 130299 --expected-initial-frame 29 \
    --output-directory "$nyl12_replay_output" \
    --evidence-directory "$nyl12_replay_output.evidence"
