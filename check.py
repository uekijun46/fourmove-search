"""General checker for fourmove-cert/2 certificates (see certlib.py for the format).

usage: python3 check.py CERT.json [CERT.json ...]

For every step it reports the method that decided "same link":
  Reidemeister : spherogram's Reidemeister simplification of one diagram gives a diagram isomorphic to the other
                 (a combinatorial proof); a witness recorded by add_witnesses.py (simplification mode and random
                 seed) is replayed, otherwise a few random seeds are tried,
  isometry     : orientation-preserving isometry of the hyperbolic exteriors (SnapPy, numerical; Gordon-Luecke
                 for knots),
  HFK          : equal knot Floer homology (evidence only, unless HFK detects the knot in question).
"""
import sys, warnings
warnings.filterwarnings('ignore')
from collections import Counter
from certlib import load, check

allok = True
for path in sys.argv[1:]:
    C = load(path)
    print(f'== {path}: {C["description"]}')
    ok, methods = check(C)
    tally = Counter(h.split(' ')[0] for _, h in methods)
    print(f'-> {"OK" if ok else "FAILED"}; methods: ' + ', '.join(f'{k} {v}' for k, v in sorted(tally.items())))
    weak = [s for s, h in methods if not h.startswith('Reidemeister')]
    if weak:
        print(f'   not decided by Reidemeister moves: {weak}')
    allok &= ok
sys.exit(0 if allok else 1)
