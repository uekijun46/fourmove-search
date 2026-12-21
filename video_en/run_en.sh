#!/bin/bash
# resumable: a finished segment has en_seg_A_B.done
cd "$(dirname "$0")"
P=en
for r in 1-3 4-6 7-9 10-12 13-15 16-18 19-21 22-24 25-27; do
  A=${r%-*}; B=${r#*-}
  S=${P}_seg_${A}_${B}
  if [ -f $S.done ]; then continue; fi
  if [ $A -eq 1 ]; then
    python3 -W ignore anim_build2.py $S.mp4 $A $B > $S.out 2>&1
  else
    PREV=$(ls ${P}_seg_*_$((A-1)).done 2>/dev/null | head -1)
    ST=${PREV%.done}_state$((A-1)).pkl
    if [ ! -f "$ST" ]; then echo "missing state $ST"; exit 1; fi
    python3 -W ignore anim_build2.py $S.mp4 $A $B --resume $ST > $S.out 2>&1
  fi
  if grep -q "total frames" $S.out; then touch $S.done; echo "finished $S $(date +%H:%M)"; else echo "segment $S failed"; tail -5 $S.out; exit 1; fi
done
echo "all done"
