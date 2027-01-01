#!/bin/bash
# the whole animation with local tidying; can be run again: it continues after the last finished part (state_NN.pkl)
cd /home/claude/w16; W=${1:-wf}; mkdir -p $W
TIDY=local WMIN=0.0 LOC0=4 LOC1=9 REP=2.7 python3 /tmp/tight/anim_local.py $W 17 >> /tmp/tight/$W.log 2>&1
echo "exit $?" >> /tmp/tight/$W.log
