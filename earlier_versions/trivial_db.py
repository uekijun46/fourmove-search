"""Database of knots known to be 4-move trivial: every diagram D_i of every certificate in results/ (each is joined to
the unknot or to a known knot by the remaining moves of its certificate).  Key: Regina's HOMFLYPT polynomial (as a
string, also for the mirror image), value: (certificate path, step index, crossings).

usage: python3 trivial_db.py OUT.pkl      (scans results/*.json, results/*/*.json)
"""
import glob, os, pickle, sys, warnings
warnings.filterwarnings('ignore')
import regina
from certlib import load, dec, mirror
from fm import diag_to_link


def homfly_key(n, adj):
    if n == 0:
        return '1'
    L = regina.Link.fromPD([[x + 1 for x in c] for c in diag_to_link(n, adj).PD_code()])
    return L.homflyAZ().str()


def build(out):
    here = os.path.dirname(os.path.abspath(__file__))
    files = sorted(glob.glob(os.path.join(here, 'results', '*.json')) + glob.glob(os.path.join(here, 'results', '*', '*.json')))
    db = {}
    for k, p in enumerate(files):
        try:
            c = load(p)
        except Exception:
            continue
        if c.get('components') != 1:
            continue
        for i, st in enumerate(c['steps']):
            D = dec(st['D'])
            if D[0] < 14:
                continue                      # small knots are recognized by SnapPy anyway
            for X in (D, mirror(*D)):
                h = homfly_key(*X)
                if h not in db or db[h][2] > D[0]:
                    db[h] = (os.path.relpath(p, here), i, D[0])
        if k % 1000 == 0:
            print(k, len(files), len(db), flush=True)
    pickle.dump(db, open(out, 'wb'))
    print('keys', len(db))


if __name__ == '__main__':
    build(sys.argv[1])
