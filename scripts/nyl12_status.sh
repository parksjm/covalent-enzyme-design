#!/usr/bin/env bash
# Render a concise summary from local native JSON state and dated audit snapshots.
set -euo pipefail
nyl12_repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cd "$nyl12_repo"
uv run python scripts/nyl12_status_summary.py
