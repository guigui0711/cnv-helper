#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"
export HOST="${HOST:-0.0.0.0}"
export PORT="${PORT:-3000}"
export AUTO_SYNC_HOURS="${AUTO_SYNC_HOURS:-24}"

exec python3 server.py
