#!/usr/bin/env bash
# Reuse the pinned 146-history exporter; horizons 10/15 require eligible inputs.
set -euo pipefail
nyl12_repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$nyl12_repo"
export PYTHONPATH="$nyl12_repo/src${PYTHONPATH:+:$PYTHONPATH}"
exec uv run --offline python qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/movie_refresh_20261129_evening/run_refresh.py "$@"
