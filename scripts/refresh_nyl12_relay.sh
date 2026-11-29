#!/usr/bin/env bash
set -euo pipefail
cd /data/jpc/covalent-enzyme-design
exec uv run python qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/latest_refresh_20261129_1800/replay_release.py "$@"
