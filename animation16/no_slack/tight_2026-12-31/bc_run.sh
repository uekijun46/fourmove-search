#!/bin/bash
# bc_run.sh SRC DST K [settings for backcalc2]: parts K-1 and K of DST without tidying between the arc moves of part K
cd /home/claude/w16; SRC=$1; DST=$2; K=$3; J=$((K-1)); P=$(printf %02d $K); Q=$(printf %02d $J); B="TIDY=local WMIN=0.0 LOC0=4 LOC1=9 REP=2.7 FILL=0"
env $B SETTLE=0 python3 /tmp/tight/reverse_arcs.py $SRC $K /tmp/tight/rev_${DST}_$P.pkl 2>&1 | grep '^picture after\|^arc moves\|Error\|error' | cut -c1-250
REV=/tmp/tight/rev_${DST}_$P.pkl python3 /tmp/tight/backcalc2.py $SRC $K /tmp/tight/plan_${DST}_$P.pkl | tail -7 | cut -c1-250 || exit 1
rm -rf $DST; cp -r $SRC $DST; rm -f $DST/part_$Q.pkl $DST/state_$Q.pkl $DST/factor_$P.txt $DST/part_$P.pkl $DST/state_$P.pkl
env $B BACK=/tmp/tight/plan_${DST}_$P.pkl python3 /tmp/tight/anim_local.py $DST $J > /tmp/tight/${DST}_$Q.log 2>&1; grep -n "adjustment in advance\|Traceback\|SWING\|new layout\|spread the diagram\|refused\|local tidying:" /tmp/tight/${DST}_$Q.log | cut -c1-220
cp $SRC/factor_$(printf %02d $((K+1))).txt /tmp/tight/keep_factor.txt
env $B NOTIDY=1 SETTLE=0 python3 /tmp/tight/anim_local.py $DST $K > /tmp/tight/${DST}_$P.log 2>&1; grep -n "no tidying\|Traceback\|SWING\|new layout\|spread the diagram\|refused\|local tidying:\|tidying stopped\|tidying left\|shape:\|longer arc.*taken\|after the 4-move" /tmp/tight/${DST}_$P.log | cut -c1-230
