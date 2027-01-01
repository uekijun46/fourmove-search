#!/bin/bash
# finish2.sh RAW W O: captions, views, checks, the continuous end, pixel check and rendering of the whole animation
cd /home/claude/w16; RAW=$1; W=$2; O=$3; L=/tmp/tight/chain2/finish_$O.log; : > $L
rm -rf $W; cp -r $RAW $W; rm -f $W/tdump_*.pkl $W/chain.json
bash /tmp/tight/fin4.sh $W $O 1-17 > /tmp/tight/fin_$O.log 2>&1; grep "diagrams found\|meets itself\|^wrong\|fixed views" /tmp/tight/fin_$O.log | cut -c1-300 >> $L
python3 /tmp/tight/fix_own.py $O 2>&1 | tail -1 >> $L
python3 /tmp/tight/endflow.py $O 270 2>&1 | tail -2 >> $L
echo "checks done $(date +%T)" >> $L
python3 px3.py $O 1 2 3 4 5 6 7 8 9 10 11 12 13 14 15 16 17 > /tmp/tight/px_$O.log 2>&1; grep flags /tmp/tight/px_$O.log | cut -c1-120 >> $L
echo "pixel check done $(date +%T)" >> $L
python3 render22.py $O > /tmp/tight/render_$O.log 2>&1 && python3 render22.py $O --join >> /tmp/tight/render_$O.log 2>&1
echo "render done $(date +%T): $(ls -la $O/fig8_cable_unknotting_*.mp4 2>/dev/null | awk '{print $5}' | tr '\n' ' ')" >> $L
