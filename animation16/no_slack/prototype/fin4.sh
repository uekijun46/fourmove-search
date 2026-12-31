#!/bin/bash
# the frames of the whole animation from the raw parts: captions, arcs, fixed views (parts KEEP), annotation, checks
set -o pipefail; cd /home/claude/w16; W=$1; O=$2; K=${3:-1-17}; rm -rf ${W}e ${O}p $O; cp -r $W ${W}e0 2>/dev/null; rm -rf ${W}e0
python3 explain16.py $W && cp -r $W ${W}e && python3 arcs21.py embed ${W}e | tail -2 && KEEP=$K python3 /tmp/tight/pace_local.py ${W}e ${O}p 1 | tail -8 | cut -c1-1500 && python3 annotate22.py ${O}p $O | tail -6 && python3 check16.py $O; python3 ud20.py $O | tail -4; python3 /tmp/tight/times.py $O | tail -3
