# 4-move search: instructions for Claude

This repository holds a computer search for 4-move trivializations of knots (Nakanishi's 4-move conjecture).
The owner is a mathematician (Jun Ueki). Report to him in Japanese. Mathematical claims must be stated exactly,
and every claim of 4-move triviality must come with a certificate that passes an independent checker.

## Main result and files

- `cert_fig8_2cable.json`: 27 four-moves taking the (2,-1)-cable of 4_1 (17 crossings) to the unknot.
  `python3 check_cert.py cert_fig8_2cable.json` re-checks it in about one second. Run this first in a new
  session to confirm that the environment works.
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

1. Never edit an existing `cert_*.json`. New results go to `results/` (create it), one certificate per knot.
2. A new certificate must store, for every step, the slot adjacency `D`, the PD code and the move, in the
   format of `cert_fig8_2cable.json`, and must pass a checker of the same strength as `check_cert.py`
   (common face, planarity, one component, orientation-preserving isometry of exteriors or equal knot Floer
   homology for each step, knot group Z at the end; or a known knot of at most 12 crossings, identified by
   SnapPy, at the end). Report which steps used HFK instead of an isometry.
3. Long runs must be resumable: write a checkpoint and a progress log at regular intervals, and commit the
   results found so far. Cloud sessions stop after a period of inactivity.
4. `kbeam.py` uses `Pool(2)`. When running on a machine with more cores, make the pool size a command-line
   option (default `os.cpu_count()`) rather than editing the constant in place.
5. Do not delete or overwrite the files used by the animation pipeline (`chain_frames.pkl`, `*2.py`, `scene.py`).

## Known gaps

- `check_cert.py` checks the start diagram against the (2,-1)-cable of 4_1 specifically; for other knots the
  start check must be generalized.
- The older certificates (`cert_trefoil_*`, `cert_T25_2_11_cable.json`) store PD codes only, without the slot
  adjacency, and `verify.py` reads the pickled paths that are not in this repository. Converting them to the
  format of `cert_fig8_2cable.json` and writing one general checker is a useful first task.
- Isometry checks are numerical (SnapPy). An independent re-check with Regina is planned.
