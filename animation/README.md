# The animation of the sequence of 16 four-moves

The video shows the sequence `../results/moves/fig8_2cable_16moves_merged2.txt` (16 four-moves; 34 arc moves before the last
4-move). The video files themselves are not in the repository.

**`video/` holds the programs of the published video** (2027-01-01, 4 min 59 s) **and their input data.** It is complete:
`bash video/make_video.sh WORK` makes the video again in a folder `WORK`, and no file of it contains a path of the machine on
which it was made. See `video/README.md`.

The other files of this folder are the earlier stages of these programs, kept as a record of how the animation was developed.
They are the working programs as they were run: they contain the paths `/home/claude/w16` (a working copy with the files of
`../earlier_versions/`, `../earlier_versions/animation_v21moves/`, this folder and `no_slack/`) and `/tmp/tight` of that
machine, and each stage uses the files of the stages before it. `ex16.txt` in this folder is the record of the same 16
four-moves used by the first animation (`../results/moves/fig8_2cable_16moves.txt` from the diagram D_1 on).

| folder | stage |
|---|---|
| `../earlier_versions/` | the drawing modules (`geom.py`, `move.py`, `move2.py`, `record.py`, `relax2.py`, `quality.py`, `render2.py`, `anim_build2.py`, `chain_frames.pkl`) |
| `../earlier_versions/animation_v21moves/` | the animation of the earlier version with 21 four-moves (`fig8_2cable_21moves.txt`): `anim21.py`, `arcs21.py`, `ribbon.py`, ... |
| this folder | the first animation of the 16 moves (2026-12-27 to 12-29): motion (`anim16.py`), captions (`explain16.py`, `annotate16.py`), checks (`check16.py`, `check_heights.py`, `check_pictures.py`), rendering (`render16.py`); below |
| `no_slack/` | the slack of the curve is taken out after every move (2026-12-29): `anim_tight.py`, `tight.py`, `straight.py`, `annotate22.py`, `render22.py` |
| `no_slack/prototype/`, `no_slack/tight_2026-12-31/` | local tidying after an arc move, merged arc moves, the first adjustments in advance (2026-12-30 and 12-31) |
| `no_slack/chain_2027-01-01/` | the first whole versions with one adjustment before every 4-move (2026-12-31 night to 2027-01-01 morning): `chain_bc3.py`, `redo2.sh`, `fin4.sh` |
| `video/` | **the published video** (2027-01-01, evening): also the parts 11 to 16 without tidying between arc moves, rounded corners, the colours of the 4-moves on two crossings, one deformation after the last 4-move |

## The first animation (2026-12-27)

Same pipeline as `../earlier_versions/animation_v21moves`, whose modules are needed: run in a copy that holds the `*.py` files and
`chain_frames.pkl` of `../earlier_versions`, `../check_moves.py`, the files of `../earlier_versions/animation_v21moves/`, and the files of
this directory.
```
python3 -c "import build_chain16 as b; b.main('ex16.txt')"        # sequence -> chain16.pkl
python3 anim16.py w16a                 # the motion (can be resumed)
python3 explain16.py w16a              # adds the scene that explains the 4-move, with parallel and antiparallel
cp -r w16a w16e; python3 arcs21.py embed w16e
python3 arcs21.py pace w16e f16 1
python3 check16.py f16                 # compares all frames with the sequence: 58 of 58 diagrams, 10669 frames
python3 annotate16.py f16 f20         # arrows for the direction of the knot, and the words parallel / antiparallel (compared with rows16.pkl); arcs that move behind are blue, and the strands in front of them have a pale red band
python3 render16.py f20 0 1 ... 17    # about 20 minutes on two cores
python3 render16.py f20 --join
```
Before the moves 11, 15 and 16 the outer arc passes above the whole diagram to the other side. This does not change the diagram on the sphere,
and it is not counted among the 37 arc moves of the sequence.

## Corrections of 2026-12-27 (over and under during a move)

After `annotate16.py`: `fix_r1.py DIR` (caption of the last move), `fix_arc.py DIR`, then `sweep.py DIR 10 'arc move 1 of 5'` and `sweep.py DIR 14 'arc move 2 of 3'` (new motions of two arcs:
level curves of a harmonic function on the region between the old and the new place), then `render16.py`.
Checks of the frames in the middle of a motion: `check_heights.py DIR` (heights at all crossings) and `check_pictures.py DIR PART...`
(the pixels along all strands and at all crossings).

## Scenes before the 4-moves on three half twists, 2026-12-29

`prelude.py f20 f21` makes the beginning of the moves 5, 10, 11, 14, 15 and 16 anew, then `render16.py f21 ...`: the two strands are red and blue from the
beginning and keep a visible distance, the three crossings slide into the circle at a limited speed, and the view is at rest before the cut.
Every new frame is checked to show the same diagram; `check16.py f21`: 58 of 58 diagrams, 11314 frames (6 min 17 s). `prelude.py` also reads `w16a`.

## The first whole versions with the adjustment in advance (2026-12-31 night to 2027-01-01 morning): `no_slack/chain_2027-01-01/`

- `chain_bc3.py` runs the whole animation part by part (`anim_local.py` makes one part). Before a 4-move the diagram is
  adjusted once, so that the arc moves after it need no tidying between them: `reverse_arcs.py`, `union.py` (the pictures of
  a part with its arc moves undone), `switch_ends.py` (the ends of the arcs), `backcalc3.py` (the way to the first picture).
- `redo2.sh` makes the frames and the video: `fin4.sh` (captions, pace, annotation, checks), `fix_own.py`, `endflow.py` (after
  the last 4-move the diagram is deformed into a circle), `px3.py` (check of the pixels), `../render22.py`.
- Checks and measurements: `check16.py`, `ud20.py`, `qscan.py`, `end_scan.py`, `end_gap.py`, `end_sheet.py`.

The pictures of the parts 3 to 10 from the first run of this kind (2026-12-31, night) are input data of the published video
(`video/data/first_run/`).
