#!/usr/bin/env bash
# helix-2 fleet: needs OPENROUTER_API_KEY, HELIX_EDITOR_SEED, HELIX_READER_SEED, and push access
# to origin (GITHUB_TOKEN if the ambient git credentials cannot push).
set -euo pipefail
cd "$(dirname "$0")/.."
source "$HOME/.nvm/nvm.sh" >/dev/null 2>&1 || true
if [ -n "${GITHUB_TOKEN:-}" ]; then
  export HELIX_PUSH_URL="https://x-access-token:${GITHUB_TOKEN}@github.com/wetwarehq/helix-2.git"
fi
exec python3 -u runner/fleet.py "$@"
