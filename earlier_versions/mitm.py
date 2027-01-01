"""Meet-in-the-middle 4-move search (forward from a hard knot, backward from knots known to be 4-move trivial).

usage:
  python3 mitm.py targets OUT                       build OUT/targets.npz (HT knots <= 14 crossings, certificate steps)
  python3 mitm.py fwd OUT TAG SEED WIDTH BUDGET     forward beam from the (2,q)-cable start (see START below)
  python3 mitm.py bwd OUT TAG SEED WIDTH BUDGET     backward beam from known 4-move trivial diagrams
  python3 mitm.py match OUT                         intersect the Alexander keys of all runs, write OUT/meets.txt

Every run is a beam search as in table_search.search (children of a beam diagram are the 4-moves between two edges of
a common face, simplified by spherogram's basic simplification; the beam is polished by the global simplification and
ranked by crossings plus noise).  Each run writes
  OUT/<TAG>.nodes   a pickle stream of beam nodes (id, parent id, move, polished diagram, key)
  OUT/<TAG>.h<k>.npy  int64 arrays of rows (key, parent node id, move index) for every child seen,
where key = hash(table_search.kkey) (absolute values of the Alexander polynomial at nine roots of unity).
Forward and backward rows with the same key are candidates for a meet; they are confirmed later by an isometry test
and the chain is rebuilt from the node streams (a backward 4-move is undone by inserting the opposite twist).
A backward run ranks by |crossings - AIM| so that it explores the plateau where the forward search lives.
"""
import os, sys, time, pickle, random, warnings
warnings.filterwarnings('ignore')
import numpy as np
from seifert import seifert_circles
from fm import insert_twist, simplify, link_to_diag, diag_to_link
from table_search import kkey, moves_of, child, volume
from certlib import enc, dec, _simplified
from algebraic import core

HERE = os.path.dirname(os.path.abspath(__file__))


def khash(n, adj):
    k = kkey(n, adj)
    if k is None:
        return None
    return hash(tuple(float(x) for x in k))


def cable_start(K, q):
    from cable_search import prefix
    from cablelib import cable_diagram
    pre, qq = prefix(K, q)
    return cable_diagram(K, qq), pre


class Recorder:
    def __init__(self, out, tag):
        self.out, self.tag = out, tag
        self.nf = open(os.path.join(out, tag + '.nodes'), 'ab')
        self.buf = []
        self.chunk = 0
        while os.path.exists(self.hpath(self.chunk)):
            self.chunk += 1

    def hpath(self, k):
        return os.path.join(self.out, f'{self.tag}.h{k}.npy')

    def node(self, rec):
        pickle.dump(rec, self.nf)

    def child(self, h, pid, mi):
        self.buf.append((h, pid, mi))
        if len(self.buf) >= 200000:
            self.flush()

    def flush(self):
        self.nf.flush()
        if self.buf:
            np.save(self.hpath(self.chunk), np.array(self.buf, dtype=np.int64))
            self.chunk += 1
            self.buf = []


def beam_run(starts, out, tag, seed, width, budget, aim=None, extra=14, noise=2.5, level=False, log=print, wcore=0.0, wvol=0.0, wseif=0.0):
    """starts: list of (diagram, label).  aim=None: rank by crossings; else by |crossings - aim|."""
    rng = random.Random(seed)
    random.seed(seed)
    rec = Recorder(out, tag)
    t0 = time.time()
    nodes = {}                    # node id -> polished diagram
    beam = []
    seen = set()
    nid = 0
    for D, label in starts:
        s = rng.randrange(10 ** 9)
        P = _simplified(D, 'global', s)
        h = khash(*P)
        if h is None or h in seen:
            continue
        seen.add(h)
        rec.node((nid, None, label, enc(*P), h, s))
        nodes[nid] = P
        beam.append(nid)
        nid += 1
    maxn = max(nodes[i][0] for i in beam) + extra
    score = (lambda k: k) if aim is None else (lambda k: abs(k - aim))
    depth = 0
    last = t0
    while time.time() - t0 < budget and beam:
        depth += 1
        cand = {}
        for pid in beam:
            bn, badj = nodes[pid]
            mvs = moves_of(bn, badj)
            for mi, mv in enumerate(mvs):
                r = child(bn, badj, mv, level)
                if r is None:
                    continue
                k, b = r
                if k > maxn:
                    continue
                h = khash(k, b)
                if h is None:
                    continue
                rec.child(h, pid, mi)
                if h in seen:
                    continue
                if h not in cand or k < cand[h][0]:
                    cc = core(k, b)
                    if cc == 0:       # an algebraic diagram: the knot is 2-algebraic, hence 4-move trivial
                        with open(os.path.join(out, 'alg.txt'), 'a') as fa:
                            fa.write(f'{tag} {pid}:{mi} {k}\n')
                    cand[h] = (k + (wcore * cc if wcore else 0), pid, mi)
            if time.time() - t0 > budget:
                break
        order = sorted(cand.items(), key=lambda kv: score(kv[1][0]) + rng.random() * noise)
        newbeam = []
        for h, (k, pid, mi) in order[:width * 3]:
            seen.add(h)
            bn, badj = nodes[pid]
            mv = moves_of(bn, badj)[mi]
            raw = insert_twist(bn, badj, mv[0], mv[1], mv[2], 4)
            s = rng.randrange(10 ** 9)
            P = _simplified(raw, 'global', s)
            rec.node((nid, pid, mi, enc(*P), h, s))
            nodes[nid] = P
            if core(*P) == 0:
                with open(os.path.join(out, 'alg.txt'), 'a') as fa:
                    fa.write(f'{tag} {nid} {P[0]}\n')
            sc = seifert_circles(*P)
            if sc <= 3:           # a closed 3-braid: 4-move trivial (reduce in B_3 / <<sigma^4>>, of order 96)
                with open(os.path.join(out, 'braid3.txt'), 'a') as fb:
                    fb.write(f'{tag} {nid} {P[0]} {sc}\n')
            newbeam.append((score(P[0] + (wcore * core(*P) if wcore else 0) + (wvol * volume(*P) if wvol else 0)
                                  + wseif * sc) + rng.random() * noise, nid))
            nid += 1
        for h, _ in order[width * 3:]:
            seen.add(h)
        keep = {x for x in beam}
        beam = [i for _, i in sorted(newbeam)[:width]]
        # forget diagrams that can no longer be expanded (they stay in the node stream)
        for i in list(nodes):
            if i not in beam:
                del nodes[i]
        if time.time() - last > 60:
            rec.flush()
            last = time.time()
            log(f'{tag} depth {depth} beam {sorted(nodes[i][0] for i in beam)[:8]} seen {len(seen)} '
                f'{time.time() - t0:.0f}s', flush=True)
        if len(seen) > 30_000_000:
            seen = set(list(seen)[-10_000_000:])
    rec.flush()


# ------------------------------------------------------------------ targets
def cert_diagrams():
    """(diagram, label) for every step diagram of every certificate in results/ (4-move trivial by that certificate)."""
    import glob, json
    out = []
    for p in sorted(glob.glob(os.path.join(HERE, 'results', '**', '*.json'), recursive=True)):
        try:
            c = json.load(open(p))
        except Exception:
            continue
        if c.get('components') != 1:
            continue
        for i, st in enumerate(c['steps']):
            out.append((dec(st['D']), ('cert', os.path.relpath(p, HERE), i)))
    return out


def build_targets(out):
    import snappy
    rows, labels = [], []
    T = snappy.HTLinkExteriors(knots_vs_links='knots')
    for i in range(len(T)):
        M = T[i]
        h = khash(*link_to_diag(M.link()))
        if h is not None:
            rows.append(h); labels.append(('HT', M.name()))
    print('HT', len(rows), flush=True)
    for D, lab in cert_diagrams():
        h = khash(*D)
        if h is not None:
            rows.append(h); labels.append(lab)
    print('total', len(rows), flush=True)
    np.save(os.path.join(out, 'targets.npy'), np.array(rows, dtype=np.int64))
    pickle.dump(labels, open(os.path.join(out, 'targets.labels.pkl'), 'wb'))


def backward_starts(seed, count=400):
    """A sample of known 4-move trivial diagrams: certificate steps (mostly 13 to 22 crossings)."""
    rng = random.Random(seed)
    cd = cert_diagrams()
    big = [x for x in cd if x[0][0] >= 15]
    rng.shuffle(big)
    return big[:count]


# ------------------------------------------------------------------ matching
def load_rows(out, prefix):
    import glob
    arrs = [np.load(p) for p in sorted(glob.glob(os.path.join(out, prefix + 'h*.npy')))]
    return np.concatenate(arrs) if arrs else np.zeros((0, 3), dtype=np.int64)


def node_keys(out, tag):
    ks = []
    with open(os.path.join(out, tag + '.nodes'), 'rb') as f:
        while True:
            try:
                r = pickle.load(f)
            except EOFError:
                break
            ks.append(r[4])
    return np.array(ks, dtype=np.int64)


def match(out):
    import glob
    tags = sorted({os.path.basename(p).split('.')[0] for p in glob.glob(os.path.join(out, '*.nodes'))})
    fwd = [t for t in tags if t.startswith('f')]
    bwd = [t for t in tags if t.startswith('b')]
    F = np.unique(np.concatenate([load_rows(out, t + '.')[:, 0] for t in fwd] + [node_keys(out, t) for t in fwd]))
    B = [load_rows(out, t + '.')[:, 0] for t in bwd] + [node_keys(out, t) for t in bwd]
    tg = np.load(os.path.join(out, 'targets.npy'))
    B = np.unique(np.concatenate(B + [tg]))
    common = np.intersect1d(F, B)
    with open(os.path.join(out, 'meets.txt'), 'w') as f:
        for h in common:
            f.write(f'{h}\n')
    print(f'forward keys {len(F)}, backward+target keys {len(B)}, common {len(common)}', flush=True)
    return common


if __name__ == '__main__':
    cmd, out = sys.argv[1], sys.argv[2]
    os.makedirs(out, exist_ok=True)
    if cmd == 'targets':
        build_targets(out)
    elif cmd == 'match':
        match(out)
    else:
        tag, seed, width, budget = sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), float(sys.argv[6])
        if cmd == 'fwd':
            K = os.environ.get('KNOT', '5_2'); q = int(os.environ.get('Q', '1'))
            if os.environ.get('START') == 'braid':
                from cablelib import braid_cable
                D = braid_cable(K, q)
            else:
                D, pre = cable_start(K, q)
            beam_run([(D, ('start', K, q, os.environ.get('START', 'cable')))], out, tag, seed, width, budget,
                     wcore=float(os.environ.get('WCORE', '0')), wvol=float(os.environ.get('WVOL', '0')),
                     wseif=float(os.environ.get('WSEIF', '0')),
                     level=bool(int(os.environ.get('LEVEL', '0'))))
        elif cmd == 'bwd':
            aim = int(os.environ.get('AIM', '21'))
            beam_run(backward_starts(seed), out, tag, seed, width, budget, aim=aim)
