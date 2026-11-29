#!/usr/bin/env bash
# Check the real shared-filesystem constraint before each new DGX stage.
set -euo pipefail
: "${NYL12_NATIVE_ENGINE:?Explicit qualified native engine required}"
: "${NYL12_FREE_RESERVE_BYTES:?Explicit disk reserve required}"
read -r available_blocks block_bytes < <(stat -f -c '%a %S' .)
if (( available_blocks * block_bytes < NYL12_FREE_RESERVE_BYTES )); then
    echo "Insufficient free space for the next stage; retaining completed data." >&2
    exit 75
fi
exec "$NYL12_NATIVE_ENGINE" "$@"
