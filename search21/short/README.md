# Short sequences and antiparallel moves

Programs for Section 3.6 (the sequences of 21 and 16 four-moves) and for Section 5 (antiparallel 4-moves) of the paper.
The C++ programs include `../src/eng5.hpp`; compile them like the programs of `../README.md`, for example
`g++ -std=c++17 -O3 -march=native -DMXN=30 -pthread -I../src -o anti anti.cpp`.

Short sequences:

- `fp.hpp`: a fingerprint of a knot (Kauffman bracket modulo a prime at two points, up to mirror image).
- `dist.cpp`: a table of distances: the knots with a diagram of at most 14 crossings, joined when one 4-move leads from one
  to the other.
- `fwd3.cpp`: from a diagram, the knots reached by g four-moves, layer by layer; it minimizes g plus the distance of the table.
- `link.cpp`: joins consecutive diagrams of a path (one 4-move, arc moves before it) with as few arc moves as possible.

Antiparallel moves (Theorem B, Theorem C):

- `anti.cpp`: the search with antiparallel 4-moves only; its output, expanded to the format of `check_moves.py`, is
  `../../results/moves/table/antiparallel.txt.xz`.
- `par.py`: orients a diagram and gives the type (parallel or antiparallel) of every 4-move of a recorded sequence.
- `hom.py`: the HOMFLYPT polynomial at t = i and the Conway polynomial (with Regina) for the diagrams of the table; it lists
  the knots with Delta = 1 modulo 2 and marks those with P(K; i, z) = 1. `special.py`, `special2.py`: the polynomials
  P(K; i, z) of all knots of the table and some statistics of them.
- `ex.py`, `ex0.py`: the condition P(K; i, z) = 1 for the 2-cables of some knots given as closures of braids; `wh.py`: the same
  for twisted Whitehead doubles.
- `prop_primes.py`: a numerical test of the algebraic step in the proof of Theorem C, for several primes.

`hom.py` and `special.py` read the list of the diagrams of the table from two files of the machine on which they were run
(`/home/claude/short/table_d.txt`, `table_n.txt`: the first diagrams of `../../results/moves/table/knots_*.txt` and their names);
these two files are not in the repository.
