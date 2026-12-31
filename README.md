# fourmove-search

Sequences of 4-moves, a checking program, and the search programs for the paper

> J. Ueki, *Unknotting the 2-cable of the figure-eight knot by 4-moves* (2026).

A 4-move inserts four half twists between two arcs of a knot diagram. Nakanishi's 4-move conjecture (1979) says that
every knot can be changed into the trivial knot by 4-moves. This repository contains

- a sequence of 21 four-moves and 29 arc moves that changes the (2,-1)-cable of the figure-eight knot (17 crossings)
  into the trivial knot: `results/moves/fig8_2cable.txt`; no 4-move of it raises the number of crossings;
- such sequences for all 59937 prime knots with at most 14 crossings (`results/moves/table/`), for the 2-cables of
  T(2,3), T(2,5), T(2,7) and for six torus knots (`results/moves/*.txt`);
- `check_moves.py`, one program of about 200 lines that checks all of these sequences from the first diagram to the
  diagram without crossings, with the standard library of Python only;
- the search programs (`search21/`, and the older ones in the root directory), and notes on the searches that did not
  succeed (`notes/`, `notes_5_2_retry.md`);
- the programs that produced the figures of the paper (`paper/figure_programs/`) and the animation (`animation21/`).

## Quick check

```
python3 check_moves.py results/moves/*.txt            # the main sequence, the sequence of 20 four-moves, and Table 3; seconds
xz -dk results/moves/table/*.xz                       # two files of about 80 MB
python3 check_moves.py --table results/moves/table/knots_a.txt results/moves/table/knots_b.txt    # 59937 knots, 3 minutes
python3 burau_check.py                                # the finite computation of the remark on T(4,n)
```
These programs need only Python 3. The next two need SnapPy (`pip install snappy`; we used version 3.3.2):
```
python3 check_table_start.py results/moves/table/knots_a.txt results/moves/table/knots_b.txt
                                                      # the first diagrams are those of the Hoste-Thistlethwaite table; 1 minute
python3 geom_check21.py animation21/chain21.pkl       # a further, numerical comparison of the knots before and after each step
```
What `check_moves.py` verifies, and the format of the files, is described at the beginning of the program and in Section 4
of the paper.

| file in `results/moves/` | knot | 4-moves | arc moves |
|---|---|---|---|
| `fig8_2cable.txt` | C(2,-1) of 4_1 | 21 | 30 (the first one leads from the braid closure to D_1) |
| `fig8_2cable_20moves.txt` | C(2,-1) of 4_1 | 20 | 59 |
| `cable_T2_3_5.txt`, `cable_T2_3_7.txt` | C(2,5), C(2,7) of T(2,3) | 6, 9 | 37, 31 |
| `cable_T2_5_9.txt`, `cable_T2_5_11.txt` | C(2,9), C(2,11) of T(2,5) | 13, 12 | 33, 38 |
| `cable_T2_7_13.txt`, `cable_T2_7_15.txt` | C(2,13), C(2,15) of T(2,7) | 27, 23 | 54, 72 |
| `T4_5.txt`, `T4_7.txt`, `T4_9.txt`, `T4_11.txt` | T(4,5), T(4,7), T(4,9), T(4,11) | 5, 5, 11, 16 | 12, 10, 33, 35 |
| `T5_6.txt`, `T5_7.txt` | T(5,6), T(5,7) | 12, 14 | 21, 87 |

## Folders

- `paper/`: the LaTeX source `ju_4move.tex`, a Japanese translation `ju_4move_ja.tex` (LuaLaTeX), `ju_4move.bib` (style `amsalpha`;
  the `.bbl` files are included) and the figures `ju_4move_fig_cells.pdf`, `ju_4move_fig_move1.pdf`, `ju_4move_fig_cable.pdf`.
  `paper/figure_programs/`: the programs for the figures (`paper_figs16.py` for the first two, `paper_figs21.py` for the third;
  `FRAMES=<folder of the motion> python3 paper_figs21.py`).
- `animation21/`: the programs of the animation of the 21 moves (see its README).
- `search21/`: the second stage of the search, with 4-moves on twist regions and arc moves (see its README).
- `notes/night_2026-12-26.md`: the last searches for T(4,13), T(5,8), T(5,9), T(6,7) and the 2-cables of knots with 5 to 8
  crossings (no new solution), and the numbers of diagrams quoted in Sections 6 and 7 of the paper.

## The first version (27 moves)

The first stage of the search gave a sequence of 27 four-moves and certificates in another format (`fourmove-cert/2`),
which are checked with SnapPy, spherogram and Regina. They are kept here, but the paper no longer depends on them:
`results/fig8_2cable.json`, `results/{3,...,14}/`, `results/cables/`, `results/torus/`, checked by `check.py` and
`check_tables.py`. The files `cert_trefoil_parallel_2cable_to_Hopf.json` and `video_en/` also belong to this version.

```
pip install snappy regina networkx
python3 check.py results/*.json                # a few seconds
python3 check.py --tries 3 results/cables/*.json results/torus/*.json
python3 check.py --tries 3 results/{3,4,5,6,7,8,9,10,11,12}/*.json   # a few minutes
python3 check.py --tries 3 results/13/*.json   # about an hour on two cores
python3 check.py --tries 3 results/14/*.json   # about 100 minutes on two cores
python3 check_tables.py                        # every chain of certificates ends at the unknot (6 minutes)
```
All checks of this version were run with SnapPy 3.3.2 (spherogram 2.4.1) and Regina 7.4.1; `requirements.txt` pins these
versions, because the recorded seeds of the Reidemeister witnesses refer to spherogram's simplification routine.

The rest of this file describes the programs of the first version in the order in which they were written.

---

# 4-move search engine (SnapPy/spherogram)

## Search over the 13-crossing knot table
- `table_search.py`: for every knot of a table (SnapPy's `HTLinkExteriors`, default 13 crossings), a knot-level beam search
  to a prime knot of at most 12 crossings identified by SnapPy (4-move trivial by Dabkowski-Jablan-Khan-Sahi) or to the
  unknot. Each solution is written as a checked certificate `results/13/<knot>.json`; every attempt is logged in
  `results/13/log.tsv` (knot, pass, status, end knot, moves, depth, peak crossings, knots seen, seconds, steps not
  decided by Reidemeister moves). Resumable; `--shard I/N` splits the table, `--workers` sets the processes.
- Status: all 9988 prime knots of 13 crossings are solved (`results/13/`, 9988 certificates). Number of 4-moves:
  1 move for 9053 knots, 2 for 675, 3 for 143, 4 for 74, 5 for 29, 6 for 11, 7 for 3 (K13a3428, K13a4696,
  K13n3983). End: a knot of 12 crossings for 4617 knots, of 11 crossings for 1384, of at most 10 crossings for
  3856, the unknot for 131. Passes: `p1` (width 12, depth 6, 60 s; 9850 solved), `p2` for the 37 knots left (width 24,
  depth 8, 300 s; 36 solved), `p3s29` for K13a3428 (width 48, depth 10, 1200 s, seed 29); the pilot pass covered the first
  101 knots.

## Knots of 14 crossings
- All 46972 prime knots of 14 crossings are solved: `results/14/<knot>.json`. The table was split into four shards by
  the index modulo 4 (`--shard I/4`), run in four sessions; the logs are `results/14/log.shardI.tsv` (count knots, not
  `solved` lines: a few knots have several), and `results/14/notes.shard0.md` describes the passes of shard 0.
  About 99% of the knots are solved by the first pass (width 12, depth 6, 60 s); the others needed wider and deeper
  passes, up to width 96 and one hour.
- Number of 4-moves: 1 move for 29745 knots, 2 for 12856, 3 for 2645, 4 for 826, 5 for 510, 6 for 194, 7 for 83,
  8 for 61, 9 for 15, 10 for 14, 11 for 7, 12 for 11, 14 for 3, 15 for 1 (K14n21998), 16 for 1 (K14a13774). Every
  certificate ends at the unknot (582) or at a prime knot of at most 12 crossings; every diagram has at most 22 crossings.
- Check of 2026-12-22 (`check.py --tries 3`, this environment): 46972 certificates OK. Of the 119008 comparisons,
  87817 are decided by spherogram's Reidemeister simplification and 31191 by Regina's rewriting; 324 of the latter are
  at intermediate steps, and in 323 of them the mirror image is excluded by the Jones polynomial (the exception is
  move 1 of K14n6992). A comparison up to mirror image is enough for 4-move triviality, because the mirror image of a
  sequence of 4-moves is a sequence of 4-moves. The same run for 13 crossings: 9988 OK, 15496 and 5852 comparisons,
  13 at intermediate steps, all with the mirror image excluded.

## Knots of at most 12 crossings
- `table_search.py --crossings c --target-max c-1` (for c = 3, ..., 12) ends only at the unknot or at a prime knot of
  fewer crossings, recorded by its Hoste-Thistlethwaite name. Certificates `results/<c>/<knot>.json`, logs
  `results/<c>/log.tsv`. Status: all 2977 prime knots of at most 12 crossings are solved (pass `s1`: width 12, depth 6,
  60 s; pass `s2` for K12a976, K12a1019, K12a1152, K12n815: width 30, depth 10, 240 s). Number of 4-moves: 1 move for
  2663 knots, 2 for 241, 3 for 32, 4 for 27, 5 for 10, 6 for 4. Every diagram of these sequences has at most 19 crossings.
  Check of 2026-12-22 (`check.py --tries 3`): 2977 certificates OK; of the 6400 comparisons, 5139 are decided by
  spherogram's Reidemeister simplification and 1261 by Regina's rewriting (7 of them at intermediate steps, with the
  mirror image excluded by the Jones polynomial). One step (K12a590) needed `add_witnesses.py --height 3`.
- `check_tables.py`: the structure of the induction. Every certificate of `results/3/`, ..., `results/12/` ends at the
  unknot or at a table knot of fewer crossings, and every other certificate under `results/` ends at the unknot, the
  Hopf link or a knot with a certificate. The 13-crossing certificates name their ends of at most 10 crossings by
  Rolfsen names; the program connects each of the 234 Rolfsen diagrams used to a diagram of the Hoste-Thistlethwaite
  table (or its mirror image) by Reidemeister moves and writes the list to `results/tables/rolfsen_ht.json`.
  With `results/14/` the program covers 59937 knots and 243 Rolfsen names (0 problems, 2026-12-22).
  With these certificates, the results of this repository no longer rely on Dabkowski-Jablan-Khan-Sahi.
- Every step of every certificate is decided by Reidemeister moves: either by spherogram's simplification
  (`Reidemeister`) or by Regina's exhaustive Reidemeister rewriting (`Regina`, see below). The last step, which
  reaches a reduced diagram of the table knot, typically needs flype-like moves that do not decrease the number of
  crossings; spherogram's simplification does not find them, but Regina's rewriting with at most 2 (in five cases 3)
  extra crossings does.
- `refind.py`: `python3 refind.py NAME OUTDIR` searches again for a knot whose certificate has a step that `check.py`
  decides only by SnapPy's isometry test (`[isometry` in its output). The end knots of `--avoid` are rejected, and only a
  certificate decided by Reidemeister moves (`Reidemeister` or `Regina`) at every step is saved. In shard 2/4 of the
  14-crossing table it gave the certificates of K14a13107, K14n3395, K14n5783 and K14n26651 (pass `fix1` in
  `results/14/log.shard2.tsv`); the fifth `fix1` knot, K14a1543, was solved by `table_search.py` with `--seed 5000`.

## (2,±1)-cables of the knots of at most 10 crossings
- `cablelib.py`: `cable_diagram(K, q)` is C_{2,q}(K) as the blackboard double of spherogram's diagram of K (writhe w)
  with q - 2w half twists added between the two lanes. Self-test against the braid construction: `python3 cablelib.py`.
- `cable_search.py`: for each K of Rolfsen's table and q = 1, -1, the certificate starts at `{"cable": {"knot": K, "q": q}}`.
  The first moves are 4-moves between the two parallel strands, which take q to q' = 2w ± 1 (diagram of 4c + 1 crossings).
  From there `table_search.search` looks for 4-moves to the unknot, a knot of at most 12 crossings, or a 13-crossing knot
  with a certificate in `results/13/` (the checker follows that certificate too). Options `--kpol` (identify polished beam
  diagrams of at most KPOL crossings), `--level`, `--noise`; resumable log `results/cables/log.tsv` (K, q, pass, status, end,
  moves, prefix twists, start crossings, depth, knots seen, seconds, weak steps).
- `fig8_cable_certs.py`: the 27 moves of `results/fig8_2cable.json` restated with the cable start, for q = -1 and (mirrored) q = 1.
- Status (November 2026): 6 cables solved, every step decided by Reidemeister moves (spherogram or Regina):
  3_1 q=+1 (3 moves, to K13n3960), 3_1 q=-1 (2 moves, to K13n4640), 4_1 q=±1 (27 moves, to the unknot),
  5_1 q=+1 (11 moves, to K13n4896), 5_1 q=-1 (9 moves, to K13n4560).
  Unsolved: all other knots of at most 8 crossings (pass `s1`: width 24, 120 s each, 64 cables; also 2-hour runs for
  5_2, 6_1, 6_2, 6_3). The beam stays at about 4c + 1 crossings (for 5_2 more than 10^6 distinct knots of at least 19
  crossings), which is above the range of SnapPy's identification (at most 14 crossings) and of the known targets.

## Night search for the 2-cable of 5_2 (December 2026, unsolved)
- `mitm.py`: forward beams from C_{2,q}(5_2) (`fwd`), backward beams from the targets (`bwd`), and the target table
  (`targets`: HTLinkExteriors and all certificate step diagrams, keyed by |Delta| at 9 roots of unity). Environment
  variables KNOT, Q, START, WCORE, WVOL, WSEIF, LEVEL. A polished node with at most 3 Seifert circles (a closed 3-braid)
  is written to OUT/braid3.txt.
- `mitm_confirm.py OUT SECONDS`: confirms key matches by volume and `is_isometric_to`; hits go to OUT/hits.txt.
- `mitm_cert.py OUT TAG NODE END [OUTFILE]`: rebuilds a forward chain as a `fourmove-cert/2` certificate.
- `algebraic.py`: the "algebraic core" (crossings left after collapsing twist and rational parts); 0 for algebraic knots.
- `seifert.py`: the number of Seifert circles of a diagram.
- `relcable.py`, `rel_search.py`: the relative formulation with the crossing circle c of the twist region (Whitehead
  link); 4-moves on C_{2,q}(U) in the complement of c, aiming at a disk bounded by c that meets the knot in at most 2 points.
- Outcome and statistics: `notes/5_2_cable_night_2026-12.md` (about 5.75 million knot keys, no hit).

## Torus knots T(p,q), p >= 4
- T(2,q) are 2-bridge and T(3,q) are closed 3-braids, so they are 4-move trivial by Przytycki; T(p,q) with p, q >= 4 are
  not covered by the known results (at least 15 crossings, not 2-algebraic, braid index p >= 4).
- `torus_search.py`: beam search from the closed braid (s1...s_{p-1})^q to a knot of at most 12 crossings or a certified
  13-crossing knot; certificates `results/torus/T_p_q.json`, log `results/torus/log.tsv`. It calls
  `table_search.search(..., witness=True)`, which records the seed of every polishing simplification, so the checker
  replays each step instead of searching (without this, checking diagrams of more than 25 crossings took hours).
  `--only 4_13,5_8` restricts the run to the given knots; `--progress` writes a per-depth log
  `results/torus/progress/T_p_q_PASS.log` and, for an unsolved knot, the 5 smallest polished diagrams with their chains
  (`T_p_q_PASS_frontier.pkl`). Snapshots of the logs are committed as `T_p_q_PASS.txt`.
- Status (November 2026): solved, every step decided by Reidemeister moves (spherogram or Regina):
  T(4,5) (1 move, to K12n591), T(4,7) (2, K13n604), T(4,9) (6, K13n4085), T(4,11) (6, K12n528), T(5,6) (8, K13n5027),
  T(5,7) (11, K13n4339). Unsolved with width 24 and 600 s: T(5,8), T(6,7), T(5,9), T(4,13).
- Pass t3 (December 2026, width 24, 7200 s each, seeds 3000-3003): still unsolved. Fewest crossings reached (polished
  diagrams): T(5,8) 32 -> 18, T(6,7) 35 -> 25, T(5,9) 36 -> 19, T(4,13) 39 -> 17. In each case the minimum was reached
  within the first 30 minutes (T(4,13) after 8 moves, T(5,8) after 7 moves) and the beam then stayed 1-3 crossings above it.
- `frontier_search.py JOB ...` (JOB = P_Q:PASS:I:SEED) continues the search from entry I of a frontier file, after
  replaying the stored chain from the closed braid, and joins the two chains into one certificate; log
  `results/torus/frontier_log.tsv`. Pass f1 (3600 s each, from the 17- and 18-crossing t3 frontier diagrams of T(4,13)
  and T(5,8), seeds 5000-5003): unsolved; fewest crossings reached T(4,13) 17, T(5,8) 16.
  An unsolved job saves its own frontier (`T_P_Q_PASS-SEED_frontier.pkl`, chains joined to the closed braid), so
  rounds can be stacked. f2 (noise 6) and f3 (width 64), 3600 s from the same t3 diagrams: again T(4,13) 17, T(5,8) 16.
  g1 (3600 s from four 16-crossing T(5,8) diagrams of f2/f3, original settings): no diagram below 16 crossings.

## Regina witnesses
- `certlib.regina_rewrite(A, B)`: simplify A by spherogram (mode `global`, recorded seed), then let Regina
  (`Link.rewrite`) enumerate every diagram reachable by Reidemeister moves with at most h extra crossings, and compare
  Regina's diagram signatures with that of B. The witness `{"regina": h, "seed": s}` is replayed by `check.py`.
- Regina's signatures identify a diagram with its mirror image. At the last step this does not matter (a knot and its
  mirror image are 4-move trivial together). At an intermediate step the mirror image is excluded when the Jones
  polynomials (Regina, exact) of the two diagrams agree and differ from that of the mirror image; the method string
  says which case occurred. Even a step decided only up to mirror image keeps the chain valid for 4-move triviality:
  if the result of the i-th move is the mirror image of D_{i+1}, the mirror image of the rest of the chain is again a
  chain of 4-moves, and it ends at the mirror image of the end, which is 4-move trivial as well.
- `add_witnesses.py [--tries N] [--jobs J] [--height H] CERT ...` records such witnesses; `check.py --tries 3` checks
  many certificates quickly, replaying the recorded witnesses.

## Certificates (format 2) and the general checker
- `results/*.json`: all certificates in one format (`fourmove-cert/2`, described in `certlib.py`): for every step the
  diagram `D` (slot adjacency), its PD code and the move, plus how the start is given (a braid word) and what the end is
  (`unknot`, `hopf`, or a known knot of at most 12 crossings).
- `python3 check.py results/*.json` checks them all. For each step it reports how "same link" was decided:
  `Reidemeister` (spherogram's Reidemeister simplification of one diagram gives a diagram isomorphic to the other, a
  combinatorial proof; the isomorphism test is `certlib.canonical_code`), `isometry` (SnapPy, numerical) or `HFK`.
- `add_witnesses.py CERT [TRIES]` searches Reidemeister simplifications with many random seeds and records the
  successful mode and seed in the certificate (`R`, `start_R`), so that `check.py` replays them in seconds.
- `convert_old.py` produced `results/` from the older `cert_*.json`. The PD-only certificates fixed the slots of a crossing
  only up to a rotation by 2; the converter resolves this by checking which choice gives the next diagram.
- A witness is either one simplification of one diagram onto the other (mode, seed, direction) or, when neither side
  simplifies onto the other, two simplifications (seeds `seed` and `seed_other`) that reach a common diagram.
- Status: all five certificates (`fig8_2cable.json` with 27 moves, `T25_2_11_cable.json`, `trefoil_2_7_cable.json`,
  `trefoil_2_5_cable.json`, `trefoil_parallel_2cable_to_hopf.json`) are decided by Reidemeister moves at every step,
  including the start (against the braid closure) and the end. They no longer depend on SnapPy's numerical isometry test
  or on knot Floer homology; `check.py results/*.json` takes about two seconds.

- `fm.py`: diagrams as slot adjacency; `insert_twist` inserts 4 half twists between two edges on a common face (= one 4-move); `simplify` = Reidemeister simplification (spherogram).
- `cables.py`: 2-cables via doubled braids. `dbl.py`: blackboard doubling of a PD diagram.
- `beam.py` / `beam3.py` / `beamL.py`: beam searches (knots / with known-knot targets / 2-component links).
- `verify.py`, `verifyL.py`: replay a saved path; each step checks that (D_i + one 4-move) and D_{i+1} have homeomorphic exteriors (isometry when hyperbolic, else homology of covers); the last step checks pi_1.
- `cert_*.json`: certificates (PD code of D_i and the move at each step).
  - `cert_trefoil_2_7_cable.json`: (2,7)-cable of the right-handed trefoil -> unknot, 8 moves.
  - `cert_trefoil_2_5_cable.json`: (2,5)-cable -> unknot, 7 moves.
  - `cert_trefoil_parallel_2cable_to_Hopf.json`: parallel 2-cable (lk 3) -> Hopf link, 5 moves.

Requires: `pip install snappy` (Python 3).

## Main result: the 2-cable of the figure-eight knot
- `cert_fig8_2cable.json`: 27 four-moves taking the (2,-1)-cable of 4_1 (17 crossings; the mirror of the
  (2,1)-cable) to the unknot. Each step stores the diagram as slot adjacency (`adj`: [c, i, d, j] means slot i
  of crossing c is joined to slot j of crossing d; slots counterclockwise, strand 0-2 under), its PD code,
  and the move [dart1, dart2, sign].
- `python3 check_cert.py cert_fig8_2cable.json` re-checks everything: the darts lie on a common face, the
  result is a planar one-component diagram, its exterior is orientation-preservingly isometric to that of the
  next diagram (Gordon-Luecke), knot Floer homology for the one non-hyperbolic step (T(2,5)), and pi_1 = Z
  at the end. The start is checked against the braid-closure (2,-1)-cable by knot Floer homology.
- Route: cable -> ... -> K13n3484 -> K12n714 -> K11n8 -> 10_136 -> 9_44 -> 8_20 -> T(2,5) -> unknot.
- `cert_T25_2_11_cable.json`: (2,11)-cable of T(2,5) -> unknot in 12 moves.

## Figures (every elementary move drawn)
- `record.py`: simplification with every elementary move recorded (R1, R2, R3, and pick-up of an over/under arc).
- `build_chain.py`: rebuilds the 27-move chain as 135 frames (`chain_frames.pkl`). Where the recorded simplification
  does not land on the certificate's diagram, it connects the two by R3 moves and arc pick-ups, or (steps 6-12, 20-21)
  chooses another 4-move on the current diagram that gives the same next knot.
- `verify_frames.py`: checks every frame transition (108 elementary moves + 27 four-moves).
- `odraw.py`: orthogonal drawings with highlights; each drawing is checked to reproduce every crossing sign.
- `build_figs.py` + `page_template.html`: the figure page.

## Continuous animation (fig8_cable_unknotting.mp4)
- `geom.py`: a knot diagram as a closed planar polyline with heights; the diagram is read off the geometry
  (transversal self-intersections, higher strand over); relaxation is a planar isotopy (non-shrinking Taubin
  smoothing + repulsion) that is checked to keep the diagram after every batch.
- `move.py`: every recorded R1/R2/R3/arc pick-up is realised as "lift an arc above (or below) the whole diagram,
  slide it to a new route, lower it". The new route crosses exactly the edges prescribed by the recorded
  after-diagram; it is found face by face as a least-cost path on a raster. Each result is checked to be
  isomorphic to the recorded after-diagram.
- `fourmove.py`: a 4-move as two fingers growing into the common face, then the finger tips are cut inside a small
  disk and reglued after two full twists (a 4-move is not an isotopy, so this step is a local surgery).
- `anim_build.py`: runs the whole chain and writes the MP4 (`python3 anim_build.py out.mp4`). Two moves
  (step 13 first R2, step 21 4-move) are preceded by a labelled re-layout of the same diagram (crossfade).

## Animation v2 (fig8_cable_unknotting_v2.mp4, 1920x1080)
- `quality.py`: visual quality of a geometry in units of the sample spacing: smallest crossing angle, smallest
  distance from a crossing to a third strand, smallest distance between strands that do not meet at a common crossing,
  smallest distance between two crossings.
- `relax2.py`: tidying isotopy with a torque that turns crossings toward right angles, repulsion of crossings from
  third strands and from each other, a long-range repulsion between crossings, and optional "balloons" that clear a disk.
  The dynamics run on a uniform resampling with smoothing measured in physical units; repulsion ignores the two
  strands of an isolated crossing (no dents at crossings) but stays on inside bigons and twists. Every batch is checked
  to keep the diagram and not to lower the quality score.
- `move2.py`: routes with genericity constraints. Each gate is put where the rest edge has the most room; the route
  crosses it perpendicularly; the least-cost search penalises closeness to strands and to crossings; the route is then
  relaxed as an elastic band inside its faces. Arc endpoints are taken close to the arc's crossings (local moves).
- `render2.py`, `anim_build2.py`: zoom to the moving region with an overview inset, tint the disk swept by the arc,
  shadow under a lifted arc, badges that separate 4-moves, isotopies and tidying, a legend panel. Moves are planned
  at the current scale and, if the route or the twist is poor, again at larger scales (a uniform rescaling, invisible
  because the camera compensates); the best plan is used. After a move the diagram is tidied and shrunk step by step
  back to the compact scale, each shrink kept only if the tidied result stays of good quality. `python3 anim_build2.py out.mp4`;
  the log records the quality after every move. No re-layout (crossfade) occurs in the whole chain.

## Partial re-rendering (scene.py, run_scenes.sh, assemble.py)
- The geometry is deterministic, so a change that affects only the 4-move scenes can be re-rendered scene by
  scene (`scene.py STEP morph fm_STEP.mp4`, two workers via `run_scenes.sh`) and spliced into the previous full
  video (`assemble.py`). The splice is made 40 frames into each 4-move, where the camera has settled and the
  frames of the old and new versions coincide.
- The finger tips become the two twisting columns by a continuous morph (checked frame by frame to keep the number
  of crossings); the finger growth stops just short of full length, so the columns never appear for a single frame.

## 5_2 cable retry (November 2026), branch claude/5_2-cable-retry
- `notes_5_2_retry.md`: what was tried and the numbers (in Japanese). Run logs in `results/cables_retry/`. No new certificate.
- `mfw_search.py`: knot-level beam ranked by crossings + LAM * MFW (Morton-Franks-Williams bound of the braid index, Regina's HOMFLYPT).
- `multi_search.py`: the same with the Tait core (`--mu`), re-polishings (`--alt`), a database of certified knots (`--db`), resume from a saved front (`--resume`) and a one-move lookahead (`--look`).
- `div_search.py`: beam in which every knot carries several polished diagrams; all their 4-moves are tried. Certificates are built with recorded seeds.
- `algebraic.py`: Conway-algebraic diagrams (Tait graph without K_4 minor), a target by Przytycki. `trivial_db.py`: HOMFLYPT database of all certificate diagrams of >= 14 crossings.
- `ringlib.py`, `ring_search.py`: closed braids with a ring c; C_{2,q}(5_2) is 4-move equivalent to the double twist along c of C_{2,q}(4_1).
- `tl_ring.py`: |coefficient of z^4| in the Kauffman bracket skein module of the complement of the ring at A = zeta16 (invariant under 4-moves there): 1 for closed 4-braids about c, sqrt(17) for the cables of 4_1 and 5_2, so they cannot be made braided about c.
- `doubled_tangles.py`: necessary condition (TL brackets at zeta16 up to a unit and band twists) for the doubles of two rational tangles to be 4-move equivalent rel boundary; within the range tested only isotopic tangles pass.
- `braid_search.py`: annealing on braid words (did not even reduce the 6-braid of the 4_1 cable).
