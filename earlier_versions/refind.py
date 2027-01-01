"""Replace a certificate that needs SnapPy's isometry test at some step: search again, avoiding given end knots.

usage: python3 refind.py NAME OUTDIR [--avoid K12a377,K12n355] [--seeds 7001,7002] [--width 12] [--depth 8]
                         [--budget 300] [--tries 200]

NAME is a table knot, for example K14n5783.  For each seed, the search of table_search.py is run with the end knots
of --avoid rejected, so that it goes on to another end knot.  The certificate is built and checked by
table_search.certificate.  The first certificate in which every step is decided by Reidemeister moves (methods
`Reidemeister` or `Regina`) is saved as OUTDIR/NAME.json; otherwise its end knot is avoided from then on, and the next
seed is tried.  Nothing in results/ is changed unless OUTDIR lies there.  Exit status 0 if a certificate was saved.

To find the certificates concerned, look for `[isometry` or `[HFK` in the output of check.py.  The log of
table_search.py does not tell these methods from `Regina`: its last column lists every step not decided by
`Reidemeister`.
"""
import argparse, os, sys
import spherogram
import table_search as ts
from fm import link_to_diag
from certlib import save

# end knots that check.py identified only by the isometry test in shard 2/4 of the 14-crossing table
AVOID = 'K12a377,K12n355,K12a39,K12a123'


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('name')
    ap.add_argument('outdir')
    ap.add_argument('--avoid', default=AVOID, help='comma-separated end knots to reject')
    ap.add_argument('--seeds', default='7001,7002,7003,7004,7005,7006')
    ap.add_argument('--width', type=int, default=12)
    ap.add_argument('--depth', type=int, default=8)
    ap.add_argument('--budget', type=float, default=300, help='seconds per seed')
    ap.add_argument('--extra', type=int, default=10)
    ap.add_argument('--tries', type=int, default=200)
    a = ap.parse_args()
    avoid = set(filter(None, a.avoid.split(',')))

    def known(k, b):
        end = ts.known_small(k, b)
        return None if end in avoid else end

    D = link_to_diag(spherogram.Link(a.name))
    for seed in map(int, a.seeds.split(',')):
        chain, end, st = ts.search(D, a.width, a.depth, a.budget, a.extra, seed, known=known)
        if chain is None:
            print(a.name, seed, 'unsolved', st, flush=True)
            continue
        cert, ok, methods, msgs = ts.certificate(a.name, chain, end, a.tries)
        weak = [(s, h) for s, h in methods if not h.startswith(('Reidemeister', 'Regina'))]
        print(a.name, seed, end, f'{len(chain)} moves', 'OK' if ok else 'CHECK FAILED', 'weak steps:', weak, flush=True)
        if ok and not weak:
            os.makedirs(a.outdir, exist_ok=True)
            path = os.path.join(a.outdir, a.name + '.json')
            save(cert, path)
            print('saved', path, flush=True)
            return 0
        avoid.add(end)
    return 1


if __name__ == '__main__':
    sys.exit(main())
