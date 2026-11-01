#!/bin/bash
# usage: sync_results.sh WORKDIR DEST INTERVAL_SECONDS PIDFILE
# Every INTERVAL seconds (and once more after the process in PIDFILE has exited), copy finished results from
# WORKDIR to DEST and commit and push them.  log.tsv is copied only up to its last complete line, and a certificate
# is copied only if it parses as JSON, so every commit is a consistent snapshot.
cd "$(dirname "$0")"
W=$1; D=$2; T=$3; P=$4
sync() {
  mkdir -p "$D"
  for f in "$W"/*.json; do
    [ -e "$f" ] || continue
    b=$(basename "$f")
    [ -e "$D/$b" ] && cmp -s "$f" "$D/$b" && continue
    python3 -c "import json,sys; json.load(open(sys.argv[1]))" "$f" 2>/dev/null && cp "$f" "$D/$b"
  done
  [ -e "$W/log.tsv" ] && python3 -c "
import sys; s = open(sys.argv[1]).read(); open(sys.argv[2], 'w').write(s[:s.rfind(chr(10)) + 1])" "$W/log.tsv" "$D/log.tsv"
  git add "$D" .gitignore >/dev/null 2>&1
  if ! git diff --cached --quiet; then
    n=$(grep -c . "$D/log.tsv")
    git -c user.name="Jun Ueki" -c user.email="uekijun46@gmail.com" commit -q -m "13-crossing search: $n knots attempted (auto-sync)

Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
Claude-Session: https://claude.ai/code/session_01VMMwGNJrBPcifHMR8d97eM"
    git push -q origin main 2>&1 | tail -1
    echo "synced $n at $(date +%H:%M)"
  fi
}
while kill -0 "$(cat "$P")" 2>/dev/null; do sleep "$T"; sync; done
sync
echo "sync finished"
