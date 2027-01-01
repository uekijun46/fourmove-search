# fourmove-search

Recorded sequences of 4-moves, the program that checks them, and the search programs for the paper

> J. Ueki, *Unknotting by 4-moves* (2027).

A 4-move replaces two arcs of a knot diagram that run side by side by four half twists, or four half twists by two such
arcs. Nakanishi's 4-move conjecture (1979) says that every knot is changed into the trivial knot by 4-moves.

## Where to find what

| In the paper | In this repository |
|---|---|
| Theorem A (2): the sequence of 16 four-moves for the (2,-1)-cable of the figure-eight knot (Section 3, Figure 5) | `results/moves/fig8_2cable_16moves_merged.txt` |
| The checking program (Section 3.4) | `check_moves.py` (about 200 lines, standard library of Python only) |
| The three sequences of Table 1 (27, 21 and 16 four-moves) | `results/moves/fig8_2cable_27moves.txt`, `fig8_2cable_21moves.txt`, `fig8_2cable_16moves_merged.txt` |
| Theorem A (1): the 59937 prime knots with at most 14 crossings | `results/moves/table/knots_a.txt.xz`, `knots_b.txt.xz` |
| Theorem A (3), (4) and Table 2: 2-cables of T(2,5) and T(2,7), six torus knots | `results/moves/cable_T2_*.txt`, `results/moves/T*.txt` |
| Theorem B and Table 3: antiparallel 4-moves for the 4734 knots with P(K; i, z) = 1 | `results/moves/table/antiparallel.txt.xz` |
| Theorem C (Alexander polynomial modulo a prime) | a proof in the paper; a numerical test of its algebraic step: `search/short/prop_primes.py` |
| How the sequences were found (Section 3.6), the numbers of Section 6 | `search/` (programs), `notes/` (searches that did not succeed) |
| The figures | `paper/figure_programs/` |
| The animation of the sequence of Figure 5 | `animation/video/` (programs and input data, `make_video.sh`; the video itself is not in the repository) |
| The LaTeX source | `paper/ju_4move.tex` (English), `paper/ju_4move_ja.tex` (Japanese) |

## How to check the sequences

```
python3 check_moves.py results/moves/*.txt            # 18 sequences (cables and torus knots); seconds
xz -dk results/moves/table/*.xz                       # three files, 170 MB in all
python3 check_moves.py --table results/moves/table/knots_a.txt results/moves/table/knots_b.txt        # 59937 knots; 3 minutes
python3 check_moves.py --table --antiparallel results/moves/table/antiparallel.txt                    # 4734 knots; 10 seconds
```
These commands need only Python 3. The program prints `OK` and the numbers of moves for each sequence, and it stops with an
error at the first move that is not allowed. What it checks, and the format of the files, is described at the beginning
of `check_moves.py` and in Section 3.4 of the paper: every file leads from the first diagram (the closure of a braid, or a
diagram of the table of knots) to the diagram without crossings by 4-moves, arc moves, and Reidemeister moves of type I
and II.

One more check needs SnapPy (`pip install snappy`; we used version 3.3.2):
```
python3 check_table_start.py results/moves/table/knots_a.txt results/moves/table/knots_b.txt
                                   # the first diagrams are those of the Hoste-Thistlethwaite table, and every knot occurs; 1 minute
```

### The files of `results/moves/`

| file | knot | 4-moves | arc moves |
|---|---|---|---|
| `fig8_2cable_16moves_merged.txt` | C(2,-1) of 4_1 | 16 | 35 (the first one leads from the braid closure to D_1) |
| `fig8_2cable_16moves_merged2.txt` | the same sequence as used by the animation | 16 | 36 |
| `fig8_2cable_16moves.txt` | an earlier record of the same 16 four-moves (three more Reidemeister moves of type II) | 16 | 35 |
| `fig8_2cable_20moves.txt` | C(2,-1) of 4_1 | 20 | 59 |
| `fig8_2cable_21moves.txt` | C(2,-1) of 4_1, the column "second" of Table 1 | 21 | 30 |
| `fig8_2cable_27moves.txt` | C(2,-1) of 4_1, the column "first" of Table 1 | 27 | 50 |
| `cable_T2_3_5.txt`, `cable_T2_3_7.txt` | C(2,5), C(2,7) of T(2,3) | 6, 9 | 37, 31 |
| `cable_T2_5_9.txt`, `cable_T2_5_11.txt` | C(2,9), C(2,11) of T(2,5) | 13, 12 | 33, 38 |
| `cable_T2_7_13.txt`, `cable_T2_7_15.txt` | C(2,13), C(2,15) of T(2,7) | 27, 23 | 54, 72 |
| `T4_5.txt`, `T4_7.txt`, `T4_9.txt`, `T4_11.txt` | T(4,5), T(4,7), T(4,9), T(4,11) | 5, 5, 11, 16 | 12, 10, 33, 35 |
| `T5_6.txt`, `T5_7.txt` | T(5,6), T(5,7) | 12, 14 | 21, 87 |
| `table/knots_a.txt.xz`, `table/knots_b.txt.xz` | the 59937 prime knots with at most 14 crossings | | |
| `table/antiparallel.txt.xz` | the 4734 of them with P(K; i, z) = 1, antiparallel 4-moves only | | |

The numbers are those printed by `check_moves.py`. In the names of files and folders, `16moves`, `20moves`, `21moves`
and `27moves` give the number of 4-moves in a sequence. All moves are 4-moves; there are no "21-moves" here.

## Folders

- `results/moves/`: the recorded sequences (above).
- `paper/`: the LaTeX source `ju_4move.tex`, the Japanese translation `ju_4move_ja.tex` (LuaLaTeX), `ju_4move.bib` (style
  `amsalpha`; the `.bbl` files are included), and the figures `ju_4move_fig_*.pdf`. `paper/figure_programs/`: the programs
  that drew the figures.
- `search/`: the search programs of the paper (C++ and Python): 4-moves on twist regions, arc moves, best-first search;
  see its README. `search/short/`: the search for short sequences and the programs for the antiparallel moves.
- `notes/`: notes on the searches that did not succeed (T(4,13), T(5,8), T(5,9), T(6,7), the 2-cables of 5_2 and of other
  knots); partly in Japanese.
- `animation/`: the programs of the animation of the sequence of Figure 5. `animation/video/` holds the programs of the
  published video with their input data (`bash animation/video/make_video.sh WORK` makes it again); the other folders are
  the earlier stages of these programs, as they were run; see its README.
- `earlier_versions/`: the earlier stages of the project. It holds the first search programs, the certificates of the first
  version (another format, checked with SnapPy, spherogram and Regina; about 60000 files for the knots with at most 14
  crossings), the drawing modules used by the figures and the animations, and the programs of the animation of the earlier
  version with 21 four-moves (`animation_v21moves/`). The paper does not depend on this folder; see its README.

`requirements.txt` lists the Python packages with the versions that we used (SnapPy 3.3.2, Regina 7.4.1); they are needed
for `check_table_start.py`, for `earlier_versions/`, and for the figures and animations, but not for `check_moves.py`.
`CLAUDE.md` holds the working instructions for the AI model with which the programs were written.

## License and citation

The programs and data are under the MIT license (`LICENSE`). To cite them, please cite the paper (`CITATION.cff`).
