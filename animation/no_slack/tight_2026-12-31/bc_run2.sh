#!/bin/bash
# bc_run2.sh SRC DST K: parts K-1 and K of DST from an existing plan /tmp/tight/plan_DST_K.pkl
cd /home/claude/w16; SRC=$1; DST=$2; K=$3; J=$((K-1)); P=$(printf %02d $K); Q=$(printf %02d $J); B="TIDY=local WMIN=0.0 LOC0=4 LOC1=9 REP=2.7 FILL=0"
rm -rf $DST; cp -r $SRC $DST; rm -f $DST/part_$Q.pkl $DST/state_$Q.pkl $DST/factor_$P.txt $DST/part_$P.pkl $DST/state_$P.pkl
env $B BACK=/tmp/tight/plan_${DST}_$P.pkl $EXTRA9 python3 /tmp/tight/anim_local.py $DST $J > /tmp/tight/${DST}_$Q.log 2>&1; grep -n "adjustment in advance\|Traceback\|Error\|SWING\|new layout\|spread the diagram\|refused\|local tidying:" /tmp/tight/${DST}_$Q.log | tail -4 | cut -c1-220
env $B NOTIDY=1 SETTLE=0 PRES=/tmp/tight/uni_${DST}_$P.pkl $EXTRA python3 /tmp/tight/anim_local.py $DST $K > /tmp/tight/${DST}_$P.log 2>&1; grep -n "no tidying\|prescribed\|Traceback\|Error\|SWING\|new layout\|spread the diagram\|refused\|local tidying:\|tidying stopped\|tidying left\|shape:\|longer arc.*taken\|after the 4-move\|quality of the states" /tmp/tight/${DST}_$P.log | cut -c1-230
