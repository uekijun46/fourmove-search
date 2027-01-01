# 4-move search: instructions for Claude

This repository holds a computer search for 4-move trivializations of knots (Nakanishi's 4-move conjecture).
The owner is a mathematician (Jun Ueki). Report to him in Japanese. Mathematical claims must be stated exactly,
and every claim of 4-move triviality must come with a certificate that passes an independent checker.

## Main result and files

- `results/moves/fig8_2cable_16moves_merged.txt`: 16 four-moves and 34 arc moves (after one arc move from the braid
  closure) taking the (2,-1)-cable of 4_1 (17 crossings) to the diagram without crossings. This is the sequence of the
  paper (`paper/`, "Unknotting by 4-moves", since 2026-12-30). `..._merged2.txt` is the same sequence with the first two
  Reidemeister II moves after the last 4-move replaced by one arc move; the animation (`animation/`) uses it.
  `fig8_2cable_16moves.txt` is an earlier record of the same 16 four-moves, with three more Reidemeister II moves.
- `results/moves/table/antiparallel.txt.xz`: sequences of antiparallel 4-moves for the 4734 prime knots with at most
  14 crossings that satisfy P(K; i, z) = 1 (Theorem B of the paper). Check: `xz -dk`, then
  `python3 check_moves.py --table --antiparallel FILE` (10 seconds).
- `results/moves/fig8_2cable_21moves.txt`: 21 four-moves and 29 arc moves (after one arc move from the braid closure) taking the
  (2,-1)-cable of 4_1 (17 crossings) to the diagram without crossings. This was the sequence of the paper and of the
  animation until 2026-12-26 (`earlier_versions/animation_v21moves/`); `fig8_2cable_27moves.txt` is the first sequence in the same format.
- `results/moves/*.txt` and `results/moves/table/*.xz`: the other sequences of the paper, among them all 59937 prime knots with at
  most 14 crossings. `python3 check_moves.py results/moves/*.txt` checks them (standard library only, seconds; the tables with
  `--table` after `xz -dk`, 3 minutes). Run this first in a new session.
- `search/`: the current search (4-moves on twist regions with k >= 2, arc moves, best-first with a weight on the class of the
  Alexander polynomial). `search/short/`: the search for short sequences and the programs for the antiparallel
  results. `animation/video/`: the programs and input data of the published video (16 four-moves, 4 min 59 s;
  `bash animation/video/make_video.sh WORK` makes it again, see its README; do not change these programs without running it
  again and comparing the frames); the other folders of `animation/` are the earlier stages, as they were run
  (`earlier_versions/animation_v21moves/`: the animation of the version with 21 four-moves). In names, write `21moves` or `v21moves` for the number of 4-moves, never a bare `21` or `21-moves`
  (that reads like a kind of move). `paper/`: the current
  paper (English and Japanese).
- Unsolved, fewest crossings reached: T(4,13) 15, T(5,8) 16, T(5,9) 18, T(6,7) 25, 2-cables of 5_2 17 and 19, of 6_1 21,
  of 6_2 22; see `notes/night_2026-12-26.md`.
- A new sequence goes to `results/moves/` in the format of `check_moves.py` and counts only if that program prints OK.
- When a file is added or moved, the table "Where to find what" of `README.md` is brought up to date in the same commit.

## The first version (27 moves, format `fourmove-cert/2`)

Since 2027-01-01 all files of this section are in `earlier_versions/`: the programs that were in the root directory, `cert_*.json`,
`chain_frames.pkl`, `video_en/`, and the certificates `results/{3,...,14}`, `results/cables`, `results/torus`, `results/*.json`
(now `earlier_versions/results/...`). Run the commands of this section inside `earlier_versions/`. The root directory keeps
`check_moves.py`, `check_table_start.py`, `results/moves/`, `paper/`, `search/`, `animation/`, `notes/`;
the root `README.md` is the guide for readers of the paper (which statement is in which file).

- `cert_fig8_2cable.json`: 27 four-moves taking the (2,-1)-cable of 4_1 (17 crossings) to the unknot.
  The same certificate in the current format is `results/fig8_2cable.json`; `python3 check.py results/*.json`
  re-checks all certificates in a few seconds. Run this first in a new session to confirm that the environment works.
- `README.md` describes every file. The search engine is `fm.py` (diagram data and the 4-move) and
  `kbeam.py` (knot-level beam search, the version that solved the figure-eight cable).
- Usage of the search: `python3 kbeam.py START.pkl WIDTH DEPTH SEED [TAG]`, where `START.pkl` is a pickled
  `(n, adj)` diagram (see `mkcables.py` for how to make one). It stops when it reaches a knot of at most
  12 crossings, which is known to be 4-move trivial (Dabkowski–Jablan–Khan–Sahi). A found chain is saved as
  `ktarget_TAG_SEED.pkl`.
- 13-crossing table: all 9988 prime knots of 13 crossings are 4-move trivial; `results/13/<knot>.json` (one
  certificate each, every step decided by Reidemeister moves) and `results/13/log.tsv`. Search: `table_search.py`
  (`--crossings`, `--pass`, `--seed`, `--only`, `--out work` with `sync_results.sh` for long runs). Checking all of
  them: `python3 check.py --tries 3 results/13/*.json` (about an hour on two cores; split the list to parallelize).

- 14-crossing table: all 46972 prime knots of 14 crossings are 4-move trivial; `results/14/<knot>.json`, logs
  `results/14/log.shard{0,1,2,3}.tsv` (four shards, `--shard I/4`). `refind.py` replaces a certificate that has a
  step decided only by the isometry test. Check: `python3 check.py --tries 3 results/14/*.json` (100 minutes on two
  cores; split the list into parts and keep the outputs, so that the run can be resumed).

- Knots of at most 12 crossings: `results/<c>/<knot>.json` for c = 3, ..., 12 (2977 certificates; each ends at the
  unknot or at a table knot of fewer crossings, found by `table_search.py --crossings c --target-max c-1`).
  `python3 check_tables.py` checks that every chain of certificates under `results/` ends at the unknot (or the Hopf
  link); with them, no result relies on Dabkowski-Jablan-Khan-Sahi any more.

- Cables of knots of at most 10 crossings (Takioka's suggestion): `cable_search.py` (see README), results in
  `results/cables/`. Solved: 3_1, 4_1, 5_1 (q = ±1). Unsolved: every other knot of at most 8 crossings (pass `s1`, 120 s
  each), and 5_2, 6_1, 6_2, 6_3 also with 2-hour runs; the search plateaus at about 4c + 1 crossings.
  Check: `python3 check.py --tries 3 results/cables/*.json`.

- Torus knots T(p,q) with p >= 4 (not covered by known results): `torus_search.py`, results in `results/torus/`.
  Solved: T(4,5), T(4,7), T(4,9), T(4,11), T(5,6), T(5,7). Unsolved (600 s, and 7200 s in pass t3): T(5,8), T(6,7), T(5,9), T(4,13);
  t3 reached 18, 25, 19, 17 crossings (`results/torus/progress/`); continuing from those diagrams with
  `frontier_search.py` (passes f1, f2 noise 6, f3 width 64, then g1 from the 16-crossing diagrams; 3600 s each)
  reached 16 for T(5,8) and 17 for T(4,13); the plain beam search seems to plateau there.
- `table_search.search(..., witness=True)` records the seeds of the polishing simplifications; use it for diagrams of
  more than about 25 crossings, otherwise check.py spends hours searching for Reidemeister witnesses.

## Setup

```
pip install --break-system-packages -r requirements.txt
```

The animation packages (scipy and below in `requirements.txt`) are needed only for figures and videos.

## Conventions

- A diagram is `(n, adj)`: crossings `0..n-1`, each with slots `0,1,2,3` counterclockwise; the strand through
  slots 0 and 2 is the under strand; `adj[(c,i)] = (d,j)` joins slot i of crossing c to slot j of crossing d.
- A 4-move is `(dart1, dart2, sign)`: the two darts lie on a common face, and `insert_twist(..., 4)` inserts
  four half twists of the given sign between the two edges.
- spherogram's `plink_data` returns crossings as (under, over), not (over, under) as its docstring says.

## Rules

1. Never edit an existing `cert_*.json` (in `earlier_versions/`). New sequences go to `results/moves/`; new certificates of the
   first version go to `earlier_versions/results/`, one certificate per knot.
2. A new sequence should be in the format of `check_moves.py` (see above). A certificate of the first version must be in the format `fourmove-cert/2` (see `certlib.py` and `results/fig8_2cable.json`):
   for every step the slot adjacency `D`, the PD code and the move, with `start` (a braid word or a name) and `end`.
   Run `python3 add_witnesses.py CERT` to record Reidemeister witnesses, then `python3 check.py CERT` must print OK.
   Report, for every step, the method that decided it (`Reidemeister`, `Regina`, `isometry` or `HFK`); a step decided only by
   `HFK` is evidence, not a proof, unless HFK is known to detect that knot.
3. Long runs must be resumable: write a checkpoint and a progress log at regular intervals, and commit the
   results found so far. Cloud sessions stop after a period of inactivity.
4. `kbeam.py` uses `Pool(2)`. When running on a machine with more cores, make the pool size a command-line
   option (default `os.cpu_count()`) rather than editing the constant in place.
5. Do not delete or overwrite the files used by the animation pipeline (`chain_frames.pkl`, `*2.py`, `scene.py`; in `earlier_versions/`).

## Known gaps

- "Reidemeister" means: spherogram's simplification, which applies only Reidemeister moves, turns one diagram into a
  diagram isomorphic to the other. The correctness of spherogram's moves is trusted. An independent replay of the
  elementary moves (as `record.py` does for the figures) would remove this dependence.
- "Regina" means: after a recorded spherogram simplification, Regina's `Link.rewrite` (exhaustive Reidemeister moves
  with at most h extra crossings) reaches a diagram whose Regina signature equals that of the target. Signatures do
  not distinguish mirror images; at intermediate steps the mirror is excluded by the Jones polynomial when possible,
  and the method string says so. Regina's implementation of the moves and of `fromPD` is trusted. The PD code passed
  to Regina is spherogram's `PD_code()`; a convention mismatch would mirror both sides alike.
- The old `check_cert.py` and `verify.py` are kept for reference; use `check.py` for everything.
- All certificates under `results/` are decided by Reidemeister moves (spherogram or Regina) at every step, so no
  step depends on SnapPy's numerical isometry test or on HFK (full check of 2026-12-22 with SnapPy 3.3.2,
  spherogram 2.4.1, Regina 7.4.1; `requirements.txt` pins these versions because the witness seeds depend on them).
- `earlier_versions/results/*.json` must contain only certificates (`python3 check.py results/*.json` inside `earlier_versions/` is
  the quick check); other result files go to subfolders, for example `earlier_versions/results/tables/rolfsen_ht.json`.
