#!/usr/bin/env bash
# Read the current deterministic checkpoint without an LLM or a new analysis.
set -euo pipefail
nyl12_repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
exec cat "$nyl12_repo/analysis/low_interaction_readiness_20261129/supervision/run_release02/latest.md"
