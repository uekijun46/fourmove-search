#!/bin/bash
# the reference run: all parts in the usual way (tidying after every arc move), with the pictures dumped (TDUMP)
cd /home/claude/w16
for k in 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17; do
  env TIDY=local WMIN=0.0 LOC0=4 LOC1=9 REP=2.7 FILL=0 TDUMP=1 python3 /tmp/tight/anim_local.py wr_raw $k > /tmp/tight/chain/ref_$(printf %02d $k).log 2>&1
  echo "part $k: $(grep -c 'SWING\|new layout\|refused\|Traceback' /tmp/tight/chain/ref_$(printf %02d $k).log) bad lines; $(tail -5 /tmp/tight/chain/ref_$(printf %02d $k).log | grep -o 'part [0-9]* done: [0-9]* frames')" >> /tmp/tight/chain/ref.log
done
echo finished >> /tmp/tight/chain/ref.log
