#!/bin/bash
# make_video.sh WORK [STAGE ...]: the video of the sequence of 16 four-moves, made in the folder WORK.
#
#   inputs   the data of this folder are copied and unpacked into WORK                                   (seconds)
#   chain    the motion of the curve, part by part (chain_bc5.py): WORK/raw                              (15 minutes on two cores)
#   frames   captions, pace, views, annotation, the last deformation: WORK/frames                        (3 minutes)
#   check    the checks of the frames: the diagrams of the sequence, over and under, the pixels          (10 minutes)
#   render   the pictures and the two video files WORK/frames/fig8_cable_unknotting_{ja,en}.mp4          (13 minutes)
#
# Without a stage, all of them in this order.  Every stage starts from the result of the stage before it, so a stage can be run again.
# The commands are those of the working scripts of 2027-01-01 (redo3.sh, fin5.sh); only the names of the folders are new.
set -e -o pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
WORK=${1:?usage: make_video.sh WORK [inputs] [chain] [frames] [check] [render]}; shift
STAGES=${*:-inputs chain frames check render}
mkdir -p "$WORK"; cd "$WORK"; mkdir -p logs
for S in $STAGES; do
  echo "== $S ($(date +%H:%M:%S))"
  case $S in
  inputs)
    cp "$HERE"/data/chain16.pkl "$HERE"/data/rows16.pkl "$HERE"/data/chain_frames.pkl "$HERE"/data/explicit_frames.pkl .
    mkdir -p first_run reference_run
    for f in "$HERE"/data/first_run/*.xz; do xz -dc "$f" > first_run/$(basename "${f%.xz}"); done
    for f in "$HERE"/data/reference_run/*.xz; do xz -dc "$f" > reference_run/$(basename "${f%.xz}"); done
    ;;
  chain)
    # RPGMIN_K: in the parts 5, 8, 9, 12, 15 the end of an arc keeps 1.3 SP from the crossings of the rest of the curve (else 0.7 SP).
    # WAYDSS: a straight motion of the whole curve is used only if the strands stay this far apart on the way.  The video was made
    # without this rule (WAYDSS=0); then the parts 15 to 17 were made again with it (part 14 ends with the adjustment for part 15).
    rm -rf raw raw_prov chain rev_tmp; mkdir -p raw
    export CDIR=chain REF=reference_run RPGMIN_K=5:1.3,8:1.3,9:1.3,12:1.3,15:1.3
    WAYDSS=0 python3 "$HERE"/chain_bc5.py raw 0 > logs/chain_1.out 2>&1
    WAYDSS=1.0 python3 "$HERE"/chain_bc5.py raw 15 > logs/chain_2.out 2>&1
    grep -c "^=== part" logs/chain_1.out logs/chain_2.out || true; tail -1 logs/chain_2.out
    ;;
  frames)
    rm -rf w1 w2 w3 frames; cp -r raw w1; rm -f w1/tdump_*.pkl w1/chain.json
    python3 "$HERE"/explain16.py w1                                     # the scene that explains the 4-move
    cp -r w1 w2; python3 "$HERE"/arcs21.py embed w2 | tail -2           # the moving arcs as marked pieces of the curve
    KEEP=1-17 python3 "$HERE"/pace_local.py w2 w3 1 > logs/pace.log 2>&1 # pace and views
    python3 "$HERE"/annotate22.py w3 frames > logs/annotate.log 2>&1    # arrows, colours, parallel / antiparallel
    { python3 "$HERE"/check16.py frames; python3 "$HERE"/ud20.py frames | tail -4; python3 "$HERE"/times.py frames | tail -3; } > logs/frames.log 2>&1
    python3 "$HERE"/fix_own.py frames > logs/fix_own.log 2>&1           # frames in which the moving arc meets itself are taken out
    python3 "$HERE"/endflow.py frames 270 > logs/endflow.log 2>&1       # after the last 4-move: one deformation into a circle
    grep "diagrams found\|meets itself\|^wrong" logs/frames.log logs/fix_own.log | cut -c1-120 || true
    ;;
  check)
    # check16.py (all diagrams of the sequence, in their order) ran in the stage "frames", before the frames after the last
    # 4-move were made one deformation without marks; its result is in logs/frames.log
    grep "diagrams found" logs/frames.log | cut -c1-120 || true
    python3 "$HERE"/ud20.py frames | tail -4
    python3 "$HERE"/px3.py frames $(seq 0 17) 2>&1 | grep flags | cut -c1-120 || true
    ;;
  render)
    python3 "$HERE"/render22.py frames > logs/render.log 2>&1
    python3 "$HERE"/render22.py frames --join >> logs/render.log 2>&1
    ls -l frames/fig8_cable_unknotting_ja.mp4 frames/fig8_cable_unknotting_en.mp4
    ;;
  *) echo "unknown stage $S"; exit 1 ;;
  esac
done
echo "== done ($(date +%H:%M:%S))"
