# The animation of the 16 moves

Same pipeline as `../animation21`, whose modules are needed: run in a copy that holds the root directory's `*.py` and `chain_frames.pkl`, the files of
`animation21/`, and the files of this directory.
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
