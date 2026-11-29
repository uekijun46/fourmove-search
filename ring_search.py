"""4-moves on C in the complement of a ring c: beam search on the 2-component link C u c.

usage: python3 ring_search.py Q [--hours 2] [--width 16] [--extra 10] [--seed 1] [--wring 0.5] [--out work/ring]

Start: C = C_{2,Q}(4_1) (closure of the cable of s1^-1 s2 s1^-1 s2) and c = a ring around the four strands of the
first doubled crossing X^-1 (ringlib.py).  Twisting twice along c turns C into J = closure(Delta_4^4 . cable) and
Delta^4 X^-1 = X^3 s1^4 s3^4, so J is 4-move equivalent to C_{2,Q}(5_2).  A 4-move on C in the complement of c
(between two edges of C) gives a 4-move on J, and an isotopy of C u c gives an isotopy of J.  So every link reached
here has J(link) = 4-move equivalent to C_{2,Q}(5_2), and the search stops when J (SnapPy: Dehn filling (1,-2) on
the cusp of c) is identified as the unknot, a prime knot of at most 12 crossings, or a 13-crossing knot with a
certificate.  Ranking: (crossings of C with itself) + WRING * (crossings involving c) + noise.
Components are tracked through spherogram's simplification by tagging the strands of every crossing.
"""
import argparse, os, pickle, random, re, sys, time, warnings
warnings.filterwarnings('ignore')
import regina, spherogram
from fm import insert_twist, diag_to_link, link_to_diag, faces
from ringlib import ring_braid_diagram
from braid_search import cable_word
from table_search import TABLE, ROOTS

K13 = re.compile(r'^K13[an]\d+$')
HERE = os.path.dirname(os.path.abspath(__file__))


def tagged_simplify(n, adj, ring, mode, seed=None):
    """Simplify the link diagram; ring = set of darts on c.  Returns (n, adj, ring darts) or None if lost."""
    if seed is not None:
        random.seed(seed)
    L = diag_to_link(n, adj)
    for x in L.crossings:
        k = x.label                                    # diag_to_link labels crossing k by k
        x._rt = ((k, 0) in ring, (k, 1) in ring)      # (under strand on c, over strand on c)
    if mode is not None:
        L.simplify(mode)
    return _read(L)


def _read(L):
    tags = []
    for comp in L.link_components:
        t = [ce.crossing._rt[ce.strand_index % 2] for ce in comp if hasattr(ce.crossing, '_rt')]
        if not t or (any(t) and not all(t)):
            return None
        tags.append(t[0])
    if sum(tags) != 1:
        return None
    ring_comp = tags.index(True)
    n, adj = link_to_diag(L)
    idx = {x: k for k, x in enumerate(L.crossings)}
    ring = set()
    for ce in L.link_components[ring_comp]:
        k = idx[ce.crossing]
        s = ce.strand_index % 2
        ring |= {(k, s), (k, s + 2)}
    for k, x in enumerate(L.crossings):
        x._rt = ((k, 0) in ring, (k, 1) in ring)
    return n, adj, ring, ring_comp


def counts(n, ring):
    cc = sum(1 for k in range(n) if (k, 0) not in ring and (k, 1) not in ring)
    return cc, n - cc


def link_key(n, adj):
    """|reduced Alexander determinant| of the (oriented) link at several roots of unity, rounded."""
    import numpy as np, cmath
    eid = {}
    for d, e in adj.items():
        k = frozenset((d, e))
        if k not in eid:
            eid[k] = len(eid)
    edge_at = {d: eid[frozenset((d, adj[d]))] for d in adj}
    par = list(range(len(eid)))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for c in range(n):
        par[find(edge_at[(c, 1)])] = find(edge_at[(c, 3)])
    enter = {}
    for c in range(n):
        for st in (0, 1):
            if (c, st) in enter:
                continue
            d = (c, st)
            while True:
                c2, i2 = adj[d]
                if (c2, i2 % 2) in enter:
                    break
                enter[(c2, i2 % 2)] = i2
                d = (c2, (i2 + 2) % 4)
    roots = sorted({find(x) for x in range(len(eid))})
    ridx = {r: k for k, r in enumerate(roots)}
    out = []
    for z in ROOTS:
        M = np.zeros((n, len(roots)), dtype=complex)
        for c in range(n):
            o = ridx[find(edge_at[(c, 1)])]
            uin = enter[(c, 0)]
            a_ = ridx[find(edge_at[(c, uin)])]
            b_ = ridx[find(edge_at[(c, (uin + 2) % 4)])]
            oin = enter[(c, 1)]
            if (uin == 0 and oin == 3) or (uin == 2 and oin == 1):
                M[c, o] += 1 - z; M[c, a_] += z; M[c, b_] += -1
            else:
                M[c, o] += z - 1; M[c, a_] += 1; M[c, b_] += -z
        out.append(round(abs(np.linalg.det(M[1:, 1:])), 4))
    return (n == 0,) + tuple(out)


def J_of(n, adj, ring_comp):
    M = diag_to_link(n, adj).exterior()
    M.dehn_fill((1, -2), ring_comp)
    return M.filled_triangulation()


def J_name(J):
    try:
        ids = [x.name() for x in J.identify()]
    except Exception:
        return None
    for x in ids:
        m = TABLE.match(x)
        if m and (m.group(1) and int(m.group(1)) in (11, 12) or m.group(2) and int(m.group(2)) <= 10):
            return x
        if K13.match(x) and os.path.exists(os.path.join(HERE, 'results', '13', x + '.json')):
            return x
    if J.fundamental_group().num_generators() == 1 and J.fundamental_group().num_relators() == 0:
        return 'unknot'
    return ('other', ids) if ids else None


def moves(n, adj, ring):
    out = []
    for f in faces(n, adj):
        fc = [d for d in f if d not in ring and adj[d] not in ring]
        for a in range(len(fc)):
            for b in range(a + 1, len(fc)):
                for s in (1, -1):
                    out.append((fc[a], fc[b], s))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('Q', type=int)
    ap.add_argument('--hours', type=float, default=2)
    ap.add_argument('--width', type=int, default=16)
    ap.add_argument('--extra', type=int, default=10)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--wring', type=float, default=0.5)
    ap.add_argument('--noise', type=float, default=2.0)
    ap.add_argument('--out', default='work/ring')
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    a.tag = a.tag or f'ring_q{a.Q:+d}_w{a.wring:g}_s{a.seed}'
    os.makedirs(a.out, exist_ok=True)
    lf = open(os.path.join(a.out, a.tag + '.log'), 'a')

    def log(s):
        print(s, flush=True); lf.write(s + '\n'); lf.flush()
    rng = random.Random(a.seed)
    w = cable_word([-1, 2, -1, 2], a.Q)
    n0, adj0, ring0 = ring_braid_diagram(w, 6, (1, 4))
    s0 = rng.randrange(10 ** 9)
    r = tagged_simplify(n0, adj0, ring0, 'global', s0)
    n, adj, ring, rc = r
    k0 = link_key(n, adj)
    best = {k0: (n, adj, ring, rc)}
    parent = {k0: None}
    seeds = {k0: s0}
    info = {k0: counts(n, ring)}
    beam, seen = [k0], {k0}
    maxn = n + a.extra
    J = J_of(n, adj, rc)
    log(f'start: {n} crossings {info[k0]}, J volume {float(J.volume()):.4f} J id {J_name(J)}')
    t0 = time.time()
    d = 0
    lowcc = info[k0][0]
    while time.time() - t0 < a.hours * 3600:
        d += 1
        cand = {}
        for key in beam:
            bn, badj, bring, brc = best[key]
            mv_ = moves(bn, badj, bring)
            rng.shuffle(mv_)
            for mv in mv_:
                r0 = insert_twist(bn, badj, mv[0], mv[1], mv[2], 4)
                if r0 is None:
                    continue
                res = tagged_simplify(r0[0], r0[1], bring, 'basic')
                if res is None:
                    continue
                k, b, rg, rcc = res
                if k > maxn:
                    continue
                ck = link_key(k, b)
                if ck in seen:
                    continue
                cc = counts(k, rg)
                sc = cc[0] + a.wring * cc[1]
                if ck not in cand or sc < cand[ck][0]:
                    cand[ck] = (sc, key, (bn, badj, bring, brc), mv, r0)
        if not cand:
            log('no candidates'); break
        order = sorted(cand.items(), key=lambda kv: kv[1][0] + rng.random() * a.noise)
        newbeam = []
        for ck, (sc, pkey, pdiag, mv, r0) in order[:a.width * 3]:
            seen.add(ck)
            sd = rng.randrange(10 ** 9)
            res = tagged_simplify(r0[0], r0[1], pdiag[2], 'global', sd)
            if res is None:
                continue
            best[ck] = res
            seeds[ck] = sd
            parent[ck] = (pkey, pdiag, mv)
            info[ck] = counts(res[0], res[2])
            lowcc = min(lowcc, info[ck][0])
            J = J_of(res[0], res[1], res[3])
            nm = J_name(J)
            if nm and not isinstance(nm, tuple):
                log(f'*** J identified as {nm} at depth {d}: link {res[0]} crossings {info[ck]}')
                chain, cur = [], ck
                while parent[cur]:
                    pk, pdg, m0 = parent[cur]
                    chain.append((pdg, m0, seeds[cur]))
                    cur = pk
                chain.reverse()
                with open(os.path.join(a.out, a.tag + '_hit.pkl'), 'wb') as f:
                    pickle.dump(dict(Q=a.Q, start=(n0, adj0, ring0), s0=s0, chain=chain, end=res, name=nm), f)
                return
            if isinstance(nm, tuple):
                log(f'  J = {nm[1]} (not a target) at link {info[ck]}')
            sc2 = info[ck][0] + a.wring * info[ck][1]
            newbeam.append((sc2 + rng.random() * a.noise, ck))
        for ck, _ in order[a.width * 3:]:
            seen.add(ck)
        beam = [ck for _, ck in sorted(newbeam)[:a.width]]
        vols = []
        for k in beam[:3]:
            try:
                vols.append(round(float(J_of(best[k][0], best[k][1], best[k][3]).volume()), 2))
            except Exception:
                vols.append(None)
        log(f'depth {d}: beam (CC, Cc) {[info[k] for k in beam[:8]]} J vol {vols} lowest CC {lowcc} '
            f'seen {len(seen)} {time.time() - t0:.0f}s')
    log('unsolved')


if __name__ == '__main__':
    main()
