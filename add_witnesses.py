"""Search Reidemeister witnesses for the steps of certificates and record them in them.

usage: python3 add_witnesses.py CERT.json [TRIES]
       python3 add_witnesses.py [--tries N] [--jobs J] [--height H] CERT.json [CERT.json ...]

For each step without a replayable witness, tries TRIES random seeds (default 3000) of spherogram's
simplification in both directions, then Regina's exhaustive Reidemeister rewriting (certlib.regina_rewrite) with
at most H extra crossings (default 2; the cost grows quickly with H).
Found witnesses are written into the certificate, so that check.py afterwards replays them deterministically
(and quickly).  Steps that stay undecided by Reidemeister moves keep the weaker method (isometry or HFK), which
check.py reports.  A certificate is rewritten only if it still checks OK.
"""
import os, sys, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
import certlib
from certlib import load, save, check


def one(args):
    path, tries = args
    C = load(path)
    ok, methods = check(C, log=lambda *a: None, tries=tries, record=True)
    if ok:
        save(C, path)
    weak = [s for s, h in methods if not h.startswith(('Reidemeister', 'Regina'))]
    regina = [s for s, h in methods if h.startswith('Regina')]
    return f'{path}: {"OK" if ok else "FAILED"}; not decided by Reidemeister moves: {weak or "none"}; ' \
           f'by Regina: {regina or "none"}'


def main():
    a = sys.argv[1:]
    tries, jobs = 3000, 1
    if len(a) == 2 and a[1].isdigit():
        a, tries = a[:1], int(a[1])
    while a and a[0].startswith('--'):
        if a[0] == '--tries':
            tries = int(a[1])
        elif a[0] == '--height':
            certlib.REGINA_HMAX = int(a[1])
        elif a[0] == '--jobs':
            jobs = int(a[1]) if a[1] != 'all' else os.cpu_count()
        a = a[2:]
    with Pool(jobs) as pool:
        for line in pool.imap(one, [(p, tries) for p in a]):
            print(line, flush=True)


if __name__ == '__main__':
    main()
