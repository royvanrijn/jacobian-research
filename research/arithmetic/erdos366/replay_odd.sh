#!/usr/bin/env bash
# Replay the odd square-center search and certify its output.
# Usage: bash replay_odd.sh [WORKERS]   (about 8 core-hours)
set -euo pipefail
export LC_ALL=C
cd "$(dirname "$0")"
tmp="$(mktemp -d)"
trap 'rm -rf "$tmp"' EXIT
python3 run_odd.py "${1:-$(nproc)}" "$tmp/logs" "$tmp/transcript.txt" > "$tmp/run.txt"
tail -1 "$tmp/run.txt"
diff -u odd-transcript.txt "$tmp/transcript.txt"
python3 certify_odd.py "$tmp/transcript.txt" odd-witnesses.json
echo 'The search reproduced the transcript and every candidate fails the lower test.'
