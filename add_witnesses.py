"""Search Reidemeister witnesses for the steps of a certificate and record them in it.

usage: python3 add_witnesses.py CERT.json [TRIES]

For each step without a replayable witness, tries TRIES random seeds (default 3000) of spherogram's
simplification in both directions.  Found witnesses are written into the certificate, so that check.py
afterwards replays them deterministically (and quickly).  Steps that stay undecided by Reidemeister moves
keep the weaker method (isometry or HFK), which check.py reports.
"""
import sys, warnings
warnings.filterwarnings('ignore')
from certlib import load, save, check

path = sys.argv[1]
tries = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
C = load(path)
ok, methods = check(C, tries=tries, record=True)
save(C, path)
weak = [s for s, h in methods if not h.startswith('Reidemeister')]
print(f'{path}: {"OK" if ok else "FAILED"}; not decided by Reidemeister moves: {weak or "none"}')
