# 4-move search: instructions for Claude

This repository holds a computer search for 4-move trivializations of knots (Nakanishi's 4-move conjecture).
The owner is a mathematician (Jun Ueki). Report to him in Japanese. Mathematical claims must be stated exactly,
and every claim of 4-move triviality must come with a certificate that passes an independent checker.

## Main result and files

- `cert_fig8_2cable.json`: 27 four-moves taking the (2,-1)-cable of 4_1 (17 crossings) to the unknot.
  The same certificate in the current format is `results/fig8_2cable.json`; `python3 check.py results/*.json`
  re-checks all certificates in a few seconds. Run this first in a new session to confirm that the environment works.
- `README.md` describes every file. The search engine is `fm.py` (diagram data and the 4-move) and
  `kbeam.py` (knot-level beam search, the version that solved the figure-eight cable).
- Usage of the search: `python3 kbeam.py START.pkl WIDTH DEPTH SEED [TAG]`, where `START.pkl` is a pickled
  `(n, adj)` diagram (see `mkcables.py` for how to make one). It stops when it reaches a knot of at most
  12 crossings, which is known to be 4-move trivial (Dabkowski–Jablan–Khan–Sahi). A found chain is saved as
  `ktarget_TAG_SEED.pkl`.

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

1. Never edit an existing `cert_*.json`. New results go to `results/`, one certificate per knot.
2. A new certificate must be in the format `fourmove-cert/2` (see `certlib.py` and `results/fig8_2cable.json`):
   for every step the slot adjacency `D`, the PD code and the move, with `start` (a braid word or a name) and `end`.
   Run `python3 add_witnesses.py CERT` to record Reidemeister witnesses, then `python3 check.py CERT` must print OK.
   Report, for every step, the method that decided it (`Reidemeister`, `isometry` or `HFK`); a step decided only by
   `HFK` is evidence, not a proof, unless HFK is known to detect that knot.
3. Long runs must be resumable: write a checkpoint and a progress log at regular intervals, and commit the
   results found so far. Cloud sessions stop after a period of inactivity.
4. `kbeam.py` uses `Pool(2)`. When running on a machine with more cores, make the pool size a command-line
   option (default `os.cpu_count()`) rather than editing the constant in place.
5. Do not delete or overwrite the files used by the animation pipeline (`chain_frames.pkl`, `*2.py`, `scene.py`).

## Known gaps

- "Reidemeister" means: spherogram's simplification, which applies only Reidemeister moves, turns one diagram into a
  diagram isomorphic to the other. The correctness of spherogram's moves is trusted. An independent replay of the
  elementary moves (as `record.py` does for the figures) would remove this dependence.
- `results/T25_2_11_cable.json`: move 1 is decided only by equal knot Floer homology (both knots are satellites, so
  the isometry test does not apply). See the log of `add_witnesses.py` for the current state.
- The old `check_cert.py` and `verify.py` are kept for reference; use `check.py` for everything.
- An independent re-check of the isometries with Regina is no longer needed for the certificates that are decided by
  Reidemeister moves at every step.
