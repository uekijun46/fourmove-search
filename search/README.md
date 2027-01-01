# The second stage of the search

- `src/eng5.hpp`: diagrams, 4-moves, arc moves ("re-routings"), canonical form. `src/night.cpp`: the best-first search.
- `src/chain0.cpp`: the sequences of the table; `src/fin.cpp`: continues a path to the diagram without crossings;
  `src/join.cpp`: arc moves between two diagrams; `src/expand.cpp`, `src/cert.hpp`: path -> sequence of moves.
- `overnight.py`: runs `night` many times with random parameters, resumable (`selftest`, `run`, `status`, `check`, `stop`).
  A target counts as solved only if `src/rcheck.py` accepts the written sequence. `start/`: the first diagrams of the
  unsolved knots.
- `src/close.cpp`: all diagrams that are reached under a bound on the crossings, by all 4-moves (k >= 0) and by arc moves that
  raise the number of crossings by at most 1; used for the numbers in Sections 6 and 7 of the paper.
- `solve.py`, `braids.py`: many short runs for the solved torus knots and cables, and the closures of braids.
- `short/`: the search for short sequences (the sequences of 21 and 16 four-moves) and the programs for the antiparallel
  4-moves; see its README.

Compile with `MXN` at least 4 larger than the number of crossings of every diagram to which moves are applied, for example
```
g++ -std=c++17 -O3 -march=native -DMXN=30 -pthread -o close src/close.cpp
./close START CAP THREADS SECONDS MILLIONS       # START: a file "n a_0 ... a_{4n-1}"
```
