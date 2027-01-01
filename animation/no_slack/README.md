# The animation without slack, 2026-12-29

After every move the slack of the curve is taken out by an isotopy of the plane, and the 4-moves on three half twists are done where the crossings lie.
The sequence is the same: `check16.py` finds the 58 diagrams in the same order. Run in the working copy described in `../README.md`, with these files added:
```
REP=2.7 python3 anim_tight.py wv2.7      # motion (tight.py: string tension and repulsion; straight.py: crossings go straight to their new places; ribbon_ip.py: the 4-move in place)
bash fin.sh wv2.7 g23                    # explain16, embed, pace, annotate22, fix_r1, and the checks
python3 step.py g23                      # the largest step between two frames while the slack is taken out (pixels)
python3 render22.py g23 0 1 ... 17 ; python3 render22.py g23 --join
```
REP is the distance kept between strands. Other values give other pictures; 2.7 needs no scene in which the outer arc goes around the diagram.
The paths `/tmp/tight` and `/home/claude/w16` in these files are those of the machine on which they were run.

## Later the same day (version g24)

- The view stays on the whole diagram during an arc move.
- `settle` in `anim_tight.py`: the final picture after an arc move is computed first; the final arc is carried back along the tightening by
  deformations of the plane that follow the rest of the curve, and the arc is moved to this place. It is used only if the final picture is then
  reached by one straight motion; otherwise an arc from an earlier state of the tightening, or the planned route as before.
- After the last 4-move: for R2 the longer arc of the face with two edges is taken back across the other one (`plan_r2`; an arc that is under at
  both crossings moves behind the diagram and is drawn in blue), the curve is only rounded between these moves, and R1 is the loop shrinking
  (`unkink`). `fix_r1.py` is not used any more: `bash fin2.sh wn4 g24`.
- `factor_NN.txt` in the working folder keeps the factor between a picture and its natural size, so that a run can be continued.
