# The animation of the second sequence (21 four-moves)

The programs import the drawing modules of `earlier_versions/` (`geom.py`, `move.py`, `move2.py`, `record.py`, `relax2.py`, `quality.py`, `render2.py`, ...),
so run them in a copy:
```
mkdir work && cp earlier_versions/*.py earlier_versions/chain_frames.pkl check_moves.py work/ && cp -r earlier_versions/animation_second_sequence/* work/ && cd work     # from the root directory
python3 check_steps.py                 # the picture of the double of 4_1 used at the beginning
python3 rcheck.py results/explicit/fig8_cable_21moves.txt
python3 build_chain21.py               # sequence -> chain21.pkl
python3 anim21.py w21                  # the motion (about 3 minutes; can be resumed)
python3 explain21.py w21               # adds the scene that explains the 4-move
cp -r w21 w21e; python3 arcs21.py embed w21e
python3 arcs21.py pace w21e f21 1
python3 check21.py f21                 # compares all frames with the sequence
python3 render21.py f21 0 1 2 ... 22   # part by part; about 25 minutes on two cores
python3 render21.py f21 --join
```
Needed: numpy, scipy, opencv, cairocffi, matplotlib, scikit-image, ffmpeg and a C compiler. `explicit_frames.pkl` (made by
`build_explicit_chain.py`) is needed for the first picture. `results/explicit/fig8_cable_21moves.txt` is the main sequence from D_1,
in an earlier form of the format of `check_moves.py`; `rcheck.py` is its checking program. `chain21.pkl` is also read by
`geom_check21.py` and by the programs of the figures.
