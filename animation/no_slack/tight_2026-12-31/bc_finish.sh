#!/bin/bash
# bc_finish.sh RAW W O K: the parts after K again, then captions, views, checks; stills of the parts K-1 and K on one sheet
cd /home/claude/w16; RAW=$1; W=$2; O=$3; K=$4; J=$((K-1))
python3 /tmp/tight/full_retry.py $RAW $((K+1)) $((K+1)) 2>&1 | tail -2
rm -rf $W; cp -r $RAW $W; bash /tmp/tight/fin4.sh $W $O 1-17 > /tmp/tight/fin_$O.log 2>&1; grep "diagrams found\|meets itself\|^wrong\|fixed views" /tmp/tight/fin_$O.log | cut -c1-260
python3 /tmp/tight/fix_own.py $O 2>&1 | tail -1; python3 px3.py $O $J $K 2>&1 | tail -2 | cut -c1-300
