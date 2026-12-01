#!/usr/bin/env bash
# Read the current deterministic checkpoint without an LLM or a new analysis.
set -euo pipefail
nyl12_repo=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
cat "$nyl12_repo/analysis/low_interaction_readiness_20261129/supervision/run_release03/latest.md"
printf '\nOriginal canonical-CI worker progress (separate from accepted result below):\n'
cat "$nyl12_repo/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/morning_latest_canonical_20261130/azalea_ci_accelerated/safe_reader/results/native_state.json"

printf '\nAccepted matching canonical confidence intervals (174 histories / 151200 observations):\n'
cat "$nyl12_repo/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/morning_latest_canonical_20261130/warm_start_missing26_publication_attempt01/publication/publication.json"

printf '\nLatest dated relay worker and analysis audit (check its observation time):\n'
cat "$nyl12_repo/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/relay_us_checkpoint_20261130_evening/status.json"
