#!/bin/bash
# redo.sh O PREV: finishing of wf_raw into O; parts equal to those of PREV keep its rendered files
cd /home/claude/w16; O=$1; PREV=$2; RAW=${3:-wf_raw}; rm -rf wg /tmp/tight/redo_$O.done; cp -r $RAW wg; rm -f wg/tdump_*.pkl wg/chain.json
bash /tmp/tight/fin4.sh wg $O 1-17 > /tmp/tight/fin_$O.log 2>&1; python3 /tmp/tight/fix_own.py $O > /tmp/tight/fix_$O.log 2>&1; python3 /tmp/tight/endflow.py $O 270 > /tmp/tight/endflow_$O.log 2>&1
CH=$(python3 -c "
print(' '.join(str(k) for k in range(18) if open('$PREV/part_%02d.pkl'%k,'rb').read()!=open('$O/part_%02d.pkl'%k,'rb').read()))")
echo "changed: $CH" > /tmp/tight/redo_$O.log
for k in $(seq 0 17); do kk=$(printf %02d $k); echo " $CH " | grep -q " $k " || cp $PREV/ja_$kk.mp4 $PREV/en_$kk.mp4 $O/; done
python3 px3.py $O $CH 2>&1 | grep flags | cut -c1-100 >> /tmp/tight/redo_$O.log
python3 render22.py $O $CH > /tmp/tight/render_$O.log 2>&1; python3 render22.py $O --join >> /tmp/tight/render_$O.log 2>&1
grep "diagrams found\|meets itself\|^wrong" /tmp/tight/fin_$O.log | cut -c1-90 >> /tmp/tight/redo_$O.log; echo done > /tmp/tight/redo_$O.done
