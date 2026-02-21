#!/usr/bin/env sh
set -eu

# Cloud Run injects PORT at runtime. Keep server port aligned unless user overrides.
if [ -n "${PORT:-}" ] && [ -z "${RDKIT_MCP_PORT:-}" ]; then
  export RDKIT_MCP_PORT="${PORT}"
fi

export RDKIT_MCP_HOST="${RDKIT_MCP_HOST:-0.0.0.0}"
export RDKIT_MCP_PORT="${RDKIT_MCP_PORT:-8080}"
export RDKIT_MCP_TRANSPORT="${RDKIT_MCP_TRANSPORT:-streamable-http}"
ROOT_DIR="$(CDPATH= cd -- "$(dirname -- "$0")/.." && pwd)"
export PYTHONPATH="${PYTHONPATH:-${ROOT_DIR}/src}"

exec python3 server.py
