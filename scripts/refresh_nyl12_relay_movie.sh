#!/usr/bin/env bash
# Replay the approved representative movie; actual DCD frame 0 is bound E–S.
set -euo pipefail
nyl12_repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$nyl12_repo"
if [[ $# -eq 1 && ( $1 == --help || $1 == -h ) ]]; then
    echo "Usage: $0 --output-directory NEW_ABSOLUTE_DIRECTORY"
    echo "Replay 120 representative native snapshots from the frozen 146-history pool."
    echo "Actual frame 0 is bound E–S; this is not continuous molecular dynamics."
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
nyl12_fix="$nyl12_campaign/analysis/representative_path_view_20261129_1925"
if [[ -e $nyl12_replay_output || -e $nyl12_replay_output.evidence ]]; then
    echo "Output and evidence directories must both be new." >&2
    exit 64
fi
export PYTHONPATH="$nyl12_repo/src${PYTHONPATH:+:$PYTHONPATH}"
"$nyl12_repo/.venv/bin/python" - "$nyl12_fix/replay_source_SHA256SUMS.txt" <<'PY_VERIFY'
import hashlib
from pathlib import Path
import sys

manifest = Path(sys.argv[1])
expected = "6b314f7c42e965e11b40c45b9af65b8a13d53ee7830ba6f90f9244de451f3f0b"
if hashlib.sha256(manifest.read_bytes()).hexdigest() != expected:
    raise ValueError("Qualified replay dependency manifest changed")
PY_VERIFY
sha256sum -c "$nyl12_fix/replay_source_SHA256SUMS.txt"
mkdir "$nyl12_replay_output.evidence"
exec uv run --offline python "$nyl12_fix/prepare_view.py" export \
    --proposal "$nyl12_fix/selection_proposal.json" \
    --approved-sha 9e8b927443c762c066363e70e852d8752d13a75167b18bc05b3184d2212c7781 \
    --output "$nyl12_replay_output" \
    --evidence "$nyl12_replay_output.evidence"
