#!/bin/bash
cd "$(dirname "$0")"
for s in "$@"; do
  [ -f fm_$s.done ] && continue
  python scene.py $s morph fm_$s.mp4 > fm_$s.out 2>&1 && grep -q "^frames" fm_$s.out && touch fm_$s.done
done
echo "scenes done $@"
