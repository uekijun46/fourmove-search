"""General checker for fourmove-cert/2 certificates (see certlib.py for the format).

usage: python3 check.py [--tries N] CERT.json [CERT.json ...]

A step without a recorded witness is searched with N random seeds (default 60); a small N makes the check of
many certificates fast, at the cost of reporting some steps as decided by isometry instead of Reidemeister moves.

For every step it reports the method that decided "same link":
  Reidemeister : spherogram's Reidemeister simplification of one diagram gives a diagram isomorphic to the other
                 (a combinatorial proof); a witness recorded by add_witnesses.py (simplification mode and random
                 seed) is replayed, otherwise a few random seeds are tried,
  isometry     : orientation-preserving isometry of the hyperbolic exteriors (SnapPy, numerical; Gordon-Luecke
                 for knots),
  Regina       : Regina's exhaustive Reidemeister rewriting reaches the other diagram (certlib.regina_rewrite),
  HFK          : equal knot Floer homology (evidence only, unless HFK detects the knot in question).
A certificate that ends at a 13-crossing knot K13... relies on results/13/<name>.json, which is checked too.
"""
import os, re, sys, warnings
warnings.filterwarnings('ignore')
from collections import Counter
from certlib import load, check

args = sys.argv[1:]
tries = 60
if args[:1] == ['--tries']:
    tries = int(args[1])
    args = args[2:]
HERE = os.path.dirname(os.path.abspath(__file__))
allok = True
queue = list(args)
done = set()
while queue:
    path = queue.pop(0)
    if os.path.abspath(path) in done:
        continue
    done.add(os.path.abspath(path))
    C = load(path)
    end = C['end']
    if isinstance(end, dict) and re.match(r'^K13[an]\d+$', end.get('known', '')):
        dep = os.path.join(HERE, 'results', '13', end['known'] + '.json')
        if not os.path.exists(dep):
            print(f'== {path}: ends at {end["known"]}, but {dep} is missing'); allok = False; continue
        queue.append(dep)
    print(f'== {path}: {C["description"]}')
    ok, methods = check(C, tries=tries)
    tally = Counter(h.split(' ')[0] for _, h in methods)
    print(f'-> {"OK" if ok else "FAILED"}; methods: ' + ', '.join(f'{k} {v}' for k, v in sorted(tally.items())))
    weak = [s for s, h in methods if not h.startswith(('Reidemeister', 'Regina'))]
    if weak:
        print(f'   not decided by Reidemeister moves: {weak}')
    allok &= ok
sys.exit(0 if allok else 1)
