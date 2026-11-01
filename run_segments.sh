#!/bin/bash
# usage: run_segments.sh PREFIX "a1-b1 a2-b2 ..."   (resumable; a finished segment has PREFIX_seg_A_B.done)
cd "$(dirname "$0")"
P=$1
for r in $2; do
  A=${r%-*}; B=${r#*-}
  S=${P}_seg_${A}_${B}
  if [ -f $S.done ]; then continue; fi
  if [ $A -eq 1 ]; then
    python anim_build2.py $S.mp4 $A $B > $S.out 2>&1
  else
    PREV=$(ls ${P}_seg_*_$((A-1)).done 2>/dev/null | head -1)
    ST=${PREV%.done}_state$((A-1)).pkl
    if [ ! -f "$ST" ]; then echo "missing state $ST"; exit 1; fi
    python anim_build2.py $S.mp4 $A $B --resume $ST > $S.out 2>&1
  fi
  if grep -q "total frames" $S.out; then touch $S.done; else echo "segment $S failed"; exit 1; fi
done
echo "all done $P"
