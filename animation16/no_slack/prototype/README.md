# Prototype of 2026-12-29: local tidying, one fixed view per part (part 10 only)

Not the version of the released video. It was made to try the following on part 10 (after move 9 up to move 10: five arc moves and one 4-move).

- `anim_local.py` (imports `../anim_tight.py`): the arc is laid down along a smooth route with longer, rounded ends (`shape`, `relax`);
  the tidying after an arc move moves only the neighbourhood of the old and the new place of the arc (`TIDY=local WMIN=0 LOC0=4 LOC1=9`);
  no frames are dropped; eight still frames after each tidying.
- `tight.py`: `tighten(..., wfun=...)`, a mobility per point; with `wfun=None` it is the version of `../tight.py`.
- `pace_local.py`: `pace.py` with the paths of `arcs21.py`, but in the parts named in `KEEP` the view is fixed: one view for each scene
  between two tidyings, shared by consecutive scenes if no scene gets smaller than `RATIO` (0.75) of its own best size; a view changes
  only during a tidying, in step with the motion of the curve.
- `fin3.sh W O PART`: explain16, embed, pace_local, annotate22, check16, ud20.  `metrics.py DIR PART`: the measures of the comparison.
  `after.py DIR PART OUT.png`: a sheet of pictures (arc on its way, arc laid down, after the tidying).

    TIDY=local WMIN=0.0 LOC0=4 LOC1=9 REP=2.7 python3 anim_local.py WORK 10     # WORK holds state_00..09.pkl and factor_NN.txt
    bash fin3.sh WORKFULL OUT 10; python3 render22.py OUT 10

Result for part 10: 58 of 58 diagrams in the order of the paper, no moving arc meets itself, no wrong crossing, no flag of px3.

## Tried after the prototype (2026-12-30), not in the clip that was sent

- `ANT=1` (default 0): room for the next arc.  The tidying before an arc move brings the strands near a sharp turn of the next arc to
  where they lie after that move.  In part 10 it did not help at the first arc (the turn is forced: the end of the arc lies inside a
  narrow U of the next strand) and it made later pictures worse.
- `WIDE=2` (default 0): the lifted arc is taken longer through the next crossings of its strand
  if the strand passes there in the same way (all over or all under).  In part 10 this is possible at the second and the third arc
  only; at the fourth arc the strand passes under another strand right after both ends of the arc.
- `tight.py`: the last smoothing is not taken if it brings two crossings closer (this gave a wrong diagram once).
- `SLIDE=1` (default 0): the arc is laid down together with the next piece of its strand at one or both ends; this piece keeps its
  crossing (where the strand does not pass like the arc), and the crossing slides along the other strand while the longer piece is
  pulled taut (`slide`, `relax(..., hfun=...)`).  The pictures are right (same diagrams, the sliding piece crosses only its strand on
  the way), but in part 10 the curve gets shorter by only 0 to 3 SP per arc if the crossings keep their distance (`SLIDEQ=0.8`); with
  `SLIDEQ=0.6` it is up to 14 SP, but then the crossings lie so close that the tidying stops and the scene of the 4-move fails.
  For comparison, the tidying after the fourth arc takes out 36 SP: this is the whole neighbourhood moving after the old arc has left.

## Second prototype (2026-12-30): the other strands are smoothed with each tidying

- `smooth_all` (in `local_states`): after the local tidying, a filter along the whole curve takes out the wiggles and keeps the long
  waves (2G - GG, Gaussian of `SMOOTH=6` points = 3 SP); no point moves by more than `SMOOTHCAP=1.5` SP.  It is taken only if the
  diagram is the same and neither crossings nor strands come closer; where the whole curve at once is not possible, piece by piece.
- `local_states` does not take a state of the tidying in which strands come close to each other (distance between strands).
- `pace_local.py`: the box of a scene contains the tidyings before and after it.  `EXT` (longest extension of an end of the arc) is 30.
- Part 10: 58 of 58 diagrams, no moving arc meets itself, no wrong crossing; px3 flags one point in one frame (at the end of the
  arc next to a crossing; the picture is right).  One view for the whole part.

## Arc moves that can be merged (2026-12-30)

- In three places of the 16-move sequence, an arc move is followed by a Reidemeister II move that takes away one crossing that the
  arc move has just made and the next crossing of the same strand (before the 4-moves 9, 10 and 15).  There the strand passes that next
  crossing in the same way as on the arc, so the longer arc can be moved at once and the two crossings are never made.
- `merge_try.py` replaces each such pair by one arc move and writes `results/moves/fig8_2cable_16moves_merged.txt`;
  `python3 check_moves.py results/moves/fig8_2cable_16moves_merged.txt` prints OK (16 four-moves, 35 arc moves, 41 R2 instead of 44;
  in the counting of the paper, 34 arc moves instead of 37).  The paper and the video still use the sequence with 37.
- `chain16_m10.pkl`: the sequence of the animation with the second and third arc move before the 4-move 10 merged; the prototype of
  part 10 was made with it (57 of 57 diagrams).  `WIDE=3` (default): the lifted arc is also taken longer geometrically where the
  strand passes the next crossing in the same way (`widen`).

## Crossings too close when an arc is laid down (found and corrected 2026-12-30)

- In the prototypes before this date, `relax` (the arc pulled taut) let a new crossing slide right next to an old one: the smallest
  distance between two crossings when an arc was laid down was 0.7 SP (after a tidying 3 SP or more).  The test that should have
  stopped this measured distances with the wrong unit: the pictures are stored larger by the factor G (about 3.9), and
  `quality(P, z, SP)` was called with the natural SP, so everything looked 3.9 times farther apart than it was.
- Now `quality` is called with `SP*g` in `anim_local.py`, and `relax` keeps the arc at `RXX = 2.6` SP from the crossings of the
  other strands (less near the ends of the arc, which lie next to a crossing of their own strand).  `closest.py DIR PART` prints the
  smallest distance between crossings in each scene; part 10: 1.8 to 2.6 SP when an arc is laid down, 2.9 SP or more after a tidying.

## The whole animation with local tidying and the merged sequence (2026-12-30)

- `chain16_merged.pkl` (from `ex16m.txt` = `results/moves/fig8_2cable_16moves_merged.txt` without its first arc move, by
  `build_chain16.py`): the sequence with the three merged arc moves, 34 arc moves (0,0,4,2,3,1,3,2,4,4,2,2,0,3,3,1) and 16 four-moves.
- `full.sh WORK`: all 18 parts with `TIDY=local WMIN=0.0 LOC0=4 LOC1=9 REP=2.7`; it continues after the last finished part.
  `fin4.sh WORK OUT 1-17`: captions, arcs, fixed views in the parts 1 to 17, annotation, `check16.py`, `ud20.py`.
  `fix_own.py OUT`: takes out a frame in which the moving arc crosses itself (a hook at an end that turns over between two frames).
- What is new in `anim_local.py` and `tight.py`:
  - While the picture is still the closure of the braid (`G[0] < 2`), the whole curve is tightened as in `anim_tight.py` (`GLOB`);
    this is the first tidying of part 3 (870 -> 263 SP).  All later tidyings are local.
  - `tight.back`, `tight.finish`: where the curve stays (weight 0), it is put back on the curve at the start after every batch, and the
    place along the curve is followed from point to point.  Before, the nearest point was taken at the end only; the resampling
    rounded far corners a little in every batch, and where two strands lie close the nearest point can be on the other strand.
  - `local_states`: the test "strands do not come closer" looks only near the place of the tidying (`quality(..., near=act)`); a
    tidying stops when the curve has gone `LOCMAX = 10` SP; the whole picture must not get worse (else the tidying is left out).
  - `relax`: after the arc is pulled taut (away from the crossings of the other strands by `RXX = 2.6` SP, which makes it follow the
    middle between crossings, a zigzag line), its ripples are taken out by a filter along the arc (`ARCSM`), with no point moved by
    more than `ARCCAP = 1.2` SP and no point closer than `RHARD = 1.8` SP to such a crossing.
- `pace_local.py`: the fixed views now run over all parts named in `KEEP` (scenes go on over the border of two parts; coordinates
  `a P + b` of `pace.py`, in which a rescaling of the picture is no jump).  A 4-move is shown closer only if this gains a factor
  `ZMIN = 1.5`; in this animation no 4-move is.
- Result (`wh`, `oH` in the work folder): 55 of 55 diagrams in order, no frame in which a moving arc meets itself, no wrong crossing,
  6 views and 5 changes of the view in 5.6 minutes.  Smallest distance between crossings: 1.7 SP when an arc is laid down, 2.8 SP
  after a tidying.  Arcs laid down with a corner at an end: 11 of 34; these are turns right next to a crossing where the arc has to
  leave its strand backwards.  `anim_local_endgap_experiment.py`: keeping the end of the arc further from that crossing makes the
  turn sharper (a hairpin), so it was not adopted.

## After the first whole version (2026-12-30, evening): one more merge, and tidying after a row of arc moves

- `merge_all.py FILE` tests every two consecutive arc moves of a sequence (also Reidemeister II moves that are not part of a 4-move)
  for one arc move with the same result.  In `fig8_2cable_16moves_merged.txt` there is exactly one such pair: the first two of the
  three Reidemeister II moves after the last 4-move (7 -> 5 -> 3 crossings) are one arc move with 4 -> 0 crossings (the arc passes
  under two strands and back).  `results/moves/fig8_2cable_16moves_merged2.txt` has this move (`check_moves.py`: OK, 36 arc moves,
  39 R2, 1 R1).  In an arc move with no crossing after it, `check_moves.py` and `rcheck.py` name the edge of the new arc by its two
  different darts (`P 0 4 7 0` and `P 0 4 1 0`); `ex16m2.txt` is the file for `build_chain16.py` (with the P line after the last
  4-move put into `last`), and `chain16_merged2.pkl` is the sequence of the animation (54 diagrams).
- `LIGHT=1` (default): when another arc move follows, the tidying after an arc move is light (`LR0 = 2`, `LR1 = 5` SP around the arc,
  stopped when the curve has gone `LIGHTMAX = 3` SP); the places of all arcs of the row are kept (`ACC`) and tidied together after
  the last one.  Reason: a full tidying after every arc move can push strands one way and the next one back.
  Motion far from the arc in the tidyings between arc moves (median, % of the picture), full / light: part 5: 2.0 / 0.6, part 9:
  5.8 / 0.8, part 10: 2.8 / 0.8, part 14: 4.9 / 0.9, part 15: 8.1 / 1.7.  A middle setting (`LR0=3 LR1=7 LIGHTMAX=5`) did not lower
  these numbers (parts 10, 14, 15 were higher than with full tidyings), so it was not taken.
  Price of the light setting: the third and fourth arc of a row are laid into a more crowded picture (more ripples; smallest distance
  between crossings 1.4 SP when an arc is laid down, 2.2 SP after a tidying).
- A light tidying can make a spike: the far end of a loop of the curve lies outside the small region and stays, while its two legs
  are pulled together (seen in part 9: a curl next to a crossing, for 70 frames).  Now `local_states` does not take a state in which
  the sharpest turn of the curve within 1 SP has grown beyond `SPIKE = 120` degrees, and a light tidying goes on until the sharpest
  turn near the arc is below `LIGHTTURN = 100` degrees.  `FILL` (default 0; tried with 14): the short piece between two moving
  pieces moves too.  This also removes the spikes, but it changed the layouts so that two parts needed a SWING (an arc taken around
  the whole diagram before the 4-move, not a move of the sequence); not taken.
- `full_retry.py WORK FIRST LOWEST`: the parts one by one, each in its own process (`anim_local.py` now writes the factor at the end
  of its last part), again with another setting if a part needs a SWING or a new layout.  The final run needed no other setting.
- Result (`wm`, `oM`): 54 of 54 diagrams in order, no frame in which a moving arc meets itself, no wrong crossing; `fix_own.py`
  took out 1 frame (part 3).  20 light tidyings; sharpest turn within 1 SP after a tidying at most 113 degrees.  Smallest distance
  between crossings: 1.2 SP when an arc is laid down (part 10; else 1.6 SP or more), 1.9 SP after a tidying.

## Adjustment in advance (2026-12-31, prototype for the parts 9 and 10)

Aim: no tidying between the arc moves of a part; the whole curve is adjusted only right before a 4-move.

1. `reverse_arcs.py SRC K rev.pkl`: from the tidy picture before the 4-move K of a run SRC with tidyings, the arc moves of part K are
   undone one by one without tidying (the program lays each arc back). The pictures X_r, ..., X_0 differ only in the arcs.
2. `union.py rev.pkl uni.pkl`: these pictures are cramped (strands 0.4 SP apart). Each picture in turn is spread, the motion is
   extended to the plane and the other pictures are carried along, until every picture has room (settings used:
   `ULAM=0.25 USTEPS=16 USWEEPS=40 UDSS=1.5 UDCC=2.2 UREP=2.2`).
3. `REV=uni.pkl BROOM=0 backcalc2.py SRC K plan.pkl`: the states of the way from the picture before the 4-move K-1 to X_0.
4. `anim_local.py` with `BACK=plan.pkl` (part K-1: its last tidying goes on to X_0) and with `NOTIDY=1 SETTLE=0 PRES=uni.pkl`
   (part K: no tidying between arc moves, each arc is laid as the next picture has it). `bc_run2.sh`, `bc_finish.sh` run this.

Result for K = 10 (run `wb_raw`, frames `oB`): adjustment before the 4-move 9 in 2 straight pieces (way 27.5 SP, 120 frames);
4 arc moves without anything between; tidying before the 4-move 10: 8.7 SP in one piece. check16: 54 of 54, ud20: wrong {},
px3 of the parts 9 and 10: no flags. Known weak points: the pictures of part 10 are about 25 % longer than the tidy ones; in the
middle of the adjustment the strands look crumpled (straight motion between two different pictures); an arc that has no crossing
after its move cannot be undone by `reverse_arcs.py` yet; a 4-move 3 -> 1 before the part is not treated.

Later on 2026-12-31: the adjustment is no longer made of long straight pieces (the strands looked crumpled in the middle).
`guided.py`: 24 small straight steps towards the target picture, the curve filtered after each step (wiggles below about 3 SP),
and a few steps of the usual tightening only where two strands cross at less than 40 degrees (`GUIDED`, `BACKSTEPS`, `BACKSIG`,
`BACKAMIN` in `anim_local.py`). `union.py` ends with one sweep of the same filter over the five pictures (total turning of the
pictures 2960-3380 -> 2440-2940 degrees; strands at least 1.4 SP, crossings at least 2.8 SP apart). Tightening after every step
or spreading again after the filter brings wrinkles back (total turning about 3000 degrees) and is not used.

Accepted by the author on 2026-12-31 (fourth version of the clip): the adjustment in 24 steps with the filter of width 3
(`BACKSIG=3`), no tightening steps (`BACKTS=0`), every point's way evened over the steps (`guided.even_path`), 170 frames
(`BACKN=170`; the fastest point moves 5.4 px per frame). These are now the defaults of `anim_local.py`.
