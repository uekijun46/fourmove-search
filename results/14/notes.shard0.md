# 14 crossings, shard 0/4: notes

All 11743 knots of shard 0 (index in SnapPy's table congruent to 0 mod 4) have a certificate in this folder;
`log.shard0.tsv` is the log of every attempt.

## Passes

| pass | width | depth | extra | budget (s) | seed | solved |
|---|---|---|---|---|---|---|
| `p1` | 12 | 6 | 10 | 60 | 1000 | 11636 |
| `p2` | 24 | 8 | 10 | 300 | 2000 | 80 |
| `p3` | 48 | 10 | 10 | 1200 | 3000 | 18 |
| `p4a` | 48 | 14 | 10 | 2400 | 4000 | 8 |
| `p5L1r0`, `p5L2r0`, `p5L3r0` | 48, 64, 96 | 16, 18, 18 | 12, 14, 14 | 2400, 3600, 3600 | 21000, 22000, 23000 | 1 (K14n21737) |

The passes `p4a` and `p5*` were run with `--only` on the knots still unsolved.

## K14n21737: three log lines, one certificate

The three `p5` passes ran in parallel on K14n21737 and wrote to the same folder. All three found a chain within
20 seconds of each other, and each certificate passed the checker when it was made, but each overwrote the
previous one:

| pass | width | moves | end |
|---|---|---|---|
| `p5L3r0` | 96 | 9 | K11n151 |
| `p5L1r0` | 48 | 16 | K12n660 |
| `p5L2r0` | 64 | 13 | K12n714 |

`K14n21737.json` is the 9-move certificate of `p5L3r0`. It was lost in the overwriting and then reproduced by
running the same command again with the same seed (the search is deterministic for a fixed seed when the time
budget is not reached; the rerun saw the same 48622 knots). The 13-move certificate of `p5L2r0` was stored here
before and is in the git history (commit 1221958). The 16-move certificate of `p5L1r0` was not kept, so its log
line is not backed by a file.

When counting from the log, count knots, not `solved` lines: K14n21737 has three.

## Remarks

- Number of 4-moves (from the certificates): 1 move for 7471 knots, 2 for 3178, 3 for 651, 4 for 206, 5 for 141,
  6 for 50, 7 for 22, 8 for 11, 9 for 5, 10 for 4, 11 for 1, 12 for 2, 14 for 1 (K14n23329).
- The number of moves of a certificate is only an upper bound, and it depends on the beam width: for K14n21737
  the widths 48, 64, 96 gave 16, 13, 9 moves. The long chains of `p3` and `p4a` (width 48) can probably be
  shortened with a wider beam.
- Every step of every certificate is decided by Reidemeister moves (`Reidemeister` or `Regina`). Four certificates
  (K14a13109, K14a13117, K14a13489, K14n8485) had one step decided only by `isometry` after `p1`;
  `add_witnesses.py --height 3` replaced it by a Regina witness.
- Check: `python3 check.py --tries 3 results/14/*.json`.
