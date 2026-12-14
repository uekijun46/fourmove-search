"""Confirm meets of mitm.py runs: forward diagrams (beam nodes and children) whose Alexander key equals that of a
target (HT knot of at most 14 crossings, certificate step) or of a backward diagram, checked by volume and then by
SnapPy's isometry test.  Runs in a loop; hits are appended to OUT/hits.txt.

usage: python3 mitm_confirm.py OUT [SLEEP] [TARGETS ...] [--once] [--no-bwd]
  TARGETS  basenames of target tables in OUT (default: targets; e.g. targets2b_3_22 for the 2-bridge knots)
"""
import os, sys, time, glob, pickle, warnings
warnings.filterwarnings('ignore')
import numpy as np
import snappy
from fm import insert_twist, diag_to_link, link_to_diag
from table_search import moves_of, child
from certlib import dec

args = [a for a in sys.argv[1:] if not a.startswith('--')]
ONCE = '--once' in sys.argv
NOBWD = '--no-bwd' in sys.argv
out = args[0]
pause = float(args[1]) if len(args) > 1 else 300
tables = args[2:] or ['targets']
tmap = {}
for tb in tables:
    TG = np.load(os.path.join(out, tb + '.npy'))
    LAB = pickle.load(open(os.path.join(out, tb + '.labels.pkl'), 'rb'))
    for h, l in zip(TG.tolist(), LAB):
        tmap.setdefault(h, []).append(l)


def ext_vol(D):
    try:
        M = diag_to_link(*D).exterior()
        for _ in range(8):
            if M.solution_type() == 'all tetrahedra positively oriented':
                return M, float(M.volume())
            M.randomize()
        return M, None
    except Exception:
        return None, None


_tvol = {}


def target_ext(lab):
    if lab not in _tvol:
        if lab[0] == 'HT':
            M = snappy.Manifold(lab[1])
            _tvol[lab] = (M, float(M.volume()))
        elif lab[0] == '2B':                    # 2-bridge knot b(p, q)
            import spherogram
            _tvol[lab] = ext_vol(link_to_diag(spherogram.RationalTangle(lab[1], lab[2]).numerator_closure()))
        elif lab[0] == 'cert':
            import json
            c = json.load(open(lab[1]))
            _tvol[lab] = ext_vol(dec(c['steps'][lab[2]]['D']))
        else:                                   # ('bwd', tag, node id or (pid, mi))
            _tvol[lab] = ext_vol(bdiag(lab))
    return _tvol[lab]


class Stream:
    """Incremental reader of a .nodes stream, keeping all diagrams (encoded)."""
    def __init__(self, tag):
        self.tag = tag
        self.path = os.path.join(out, tag + '.nodes')
        self.pos = 0
        self.enc = {}
        self.key = {}

    def update(self):
        new = []
        with open(self.path, 'rb') as f:
            f.seek(self.pos)
            while True:
                p = f.tell()
                try:
                    r = pickle.load(f)
                except Exception:
                    self.pos = p
                    break
                self.enc[r[0]] = r[3]
                self.key[r[0]] = r[4]
                new.append(r)
        return new

    def child_diag(self, pid, mi):
        P = dec(self.enc[pid])
        mv = moves_of(*P)[mi]
        return insert_twist(*P, mv[0], mv[1], mv[2], 4)


streams = {}
seen_rows = {}
bkeys = {}          # key -> ('bwd', tag, nid) or ('bwd', tag, (pid, mi))


def bdiag(lab):
    s = streams[lab[1]]
    if isinstance(lab[2], tuple):
        return s.child_diag(*lab[2])
    return dec(s.enc[lab[2]])


def confirm(D, labs, where):
    M, v = ext_vol(D)
    if M is None or v is None:
        return
    for lab in labs[:6]:
        try:
            N, w = target_ext(lab)
        except Exception:
            continue
        if N is None or w is None or abs(v - w) > 1e-4:
            continue
        try:
            iso = M.is_isometric_to(N)
        except Exception:
            iso = None
        if iso:
            msg = f'HIT {where} {lab} vol {v:.6f} crossings {D[0]}'
            print(msg, flush=True)
            with open(os.path.join(out, 'hits.txt'), 'a') as f:
                f.write(msg + '\n')
            return True


while True:
    t0 = time.time()
    for p in glob.glob(os.path.join(out, '*.nodes')):
        tag = os.path.basename(p).split('.')[0]
        if tag not in streams:
            streams[tag] = Stream(tag)
            seen_rows[tag] = set()
    # backward keys
    for tag, s in streams.items():
        if tag.startswith('b') and not NOBWD:
            for r in s.update():
                bkeys.setdefault(r[4], []).append(('bwd', tag, r[0]))
            for hp in sorted(glob.glob(os.path.join(out, tag + '.h*.npy'))):
                if hp in seen_rows[tag]:
                    continue
                seen_rows[tag].add(hp)
                for h, pid, mi in np.load(hp).tolist():
                    if len(bkeys.get(h, ())) < 3:
                        bkeys.setdefault(h, []).append(('bwd', tag, (pid, mi)))
    ncand = 0
    for tag, s in streams.items():
        if not tag.startswith('f'):
            continue
        for r in s.update():
            labs = tmap.get(r[4], []) + bkeys.get(r[4], [])
            if labs:
                ncand += 1
                confirm(dec(r[3]), labs, (tag, r[0]))
        for hp in sorted(glob.glob(os.path.join(out, tag + '.h*.npy'))):
            if hp in seen_rows[tag]:
                continue
            seen_rows[tag].add(hp)
            done = set()
            for h, pid, mi in np.load(hp).tolist():
                if h in done:
                    continue
                labs = tmap.get(h, []) + bkeys.get(h, [])
                if labs:
                    done.add(h)
                    ncand += 1
                    confirm(s.child_diag(pid, mi), labs, (tag, (pid, mi)))
    print(f'{time.strftime("%H:%M:%S")} pass: {ncand} candidates, {len(bkeys)} backward keys, '
          f'{time.time() - t0:.0f}s', flush=True)
    if ONCE:
        break
    time.sleep(pause)
