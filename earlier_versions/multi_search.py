"""Knot-level beam search for 4-moves, ranked by crossings + LAM * MFW + MU * (Tait core), with extended targets.

usage: python3 mfw_search.py K Q [--lam 4] [--width 24] [--hours 2] [--extra 10] [--seed 1] [--noise 2.5]
                             [--out work/mfw] [--tag TAG] [--kpol 20]

The crossing-number beam (table_search.search) stalls on C_{2,q}(5_2) at about 19-21 crossings.  This search adds a
second coordinate: MFW(K) = span_a(HOMFLYPT)/2 + 1 (Regina, exact), a lower bound for the braid index that is
sharp for most small knots.  Along the solved chain of the (2,-1)-cable of 4_1 it falls 6 -> 5 -> 4 -> 3 -> 2
while the crossing number stays at 17-18, so it measures progress that the crossing number does not see.
Children are deduplicated by (Alexander key, MFW).  Targets as in cable_search.py: the unknot, a prime knot of at
most 12 crossings, or a 13-crossing knot with a certificate in results/13/.  Polished diagrams are computed with
recorded seeds, so a solution is written as a certificate (fourmove-cert/2) whose steps check.py replays.
A diagram with at most 3 Seifert circles (a closed 3-braid by Yamada-Vogel, 4-move trivial by Przytycki) is saved
to <out>/<tag>_3braid.pkl when it appears; the search goes on.
Extended targets (--mu, --alt): a polished diagram (or one of ALT re-polishings) that is Conway algebraic
(algebraic.tait_core == 0; 4-move trivial by Przytycki), has at most 3 Seifert circles, or has the HOMFLYPT of a
knot in a certificate (trivial_db.py, --db) is saved to <out>/<tag>_hits.pkl and ends the search.
Progress: <out>/<tag>.log; the lowest-MFW diagrams with their chains: <out>/<tag>_front.pkl (rewritten each depth).
"""
import argparse, os, pickle, random, re, sys, time, warnings
warnings.filterwarnings('ignore')
import regina
from fm import insert_twist, simplify, diag_to_link
from certlib import FORMAT, enc, pd_of, check, save, _simplified
from table_search import moves_of, kkey
from cable_search import prefix, known13
from cablelib import cable_diagram
from algebraic import tait_core
from trivial_db import homfly_key


def _xexps(s):
    s = s.strip()
    if s.startswith('-'):
        s = s[1:]
    out = []
    for t in re.split(r' [+-] ', s):
        m = re.search(r'x\^(-?\d+)', t)
        if m:
            out.append(int(m.group(1)))
        elif re.search(r'x(?!\^)', t):
            out.append(1)
        else:
            out.append(0)
    return out


def mfw(n, adj):
    """Morton-Franks-Williams lower bound for the braid index (Regina's HOMFLYPT in the variables (alpha, z))."""
    if n == 0:
        return 1
    L = regina.Link.fromPD([[x + 1 for x in c] for c in diag_to_link(n, adj).PD_code()])
    e = _xexps(L.homflyAZ().str())
    return (max(e) - min(e)) // 2 + 1


def seifert_circles(n, adj):
    """Number of Seifert circles of the diagram (an upper bound for the braid index, by Yamada)."""
    if n == 0:
        return 1
    pd = diag_to_link(n, adj).PD_code()
    N = 2 * len(pd)
    succ = {}
    for a, b, c, d in pd:                 # a: incoming under, c: outgoing under
        if (b + 1) % N == d % N:
            io, oo = b, d
        else:
            io, oo = d, b
        succ[a] = oo
        succ[io] = c
    seen, cnt = set(), 0
    for e in succ:
        if e in seen:
            continue
        cnt += 1
        while e not in seen:
            seen.add(e)
            e = succ[e]
    return cnt


def chain_to(key, parent, last=None):
    chain, cur = [], key
    if last is not None:
        chain.append(last)
    while parent[cur]:
        pk, pdiag, mv0 = parent[cur]
        chain.append((pdiag, mv0))
        cur = pk
    chain.reverse()
    return chain


def seeds_to(key, parent, wit):
    out, cur = [], key
    while parent[cur]:
        out.append(wit[cur])
        cur = parent[cur][0]
    out.reverse()
    return out


def run(D, a, log, polished=False):
    rng = random.Random(a.seed)
    random.seed(a.seed)
    t0 = time.time()
    s0 = rng.randrange(10 ** 9)
    n, adj = D if polished else _simplified(D, 'global', s0)
    m0 = mfw(n, adj)
    k0 = (kkey(n, adj), m0)
    best = {k0: (n, adj)}
    info = {k0: (n, m0)}
    parent = {k0: None}
    wit = {}
    beam, seen = [k0], {k0}
    maxn = n + a.extra
    lowest = {}                              # mfw -> fewest crossings seen
    coreinfo = {}
    lookinfo = {}
    DB = pickle.load(open(a.db, 'rb')) if a.db else None
    log(f'start {n} crossings, mfw {m0}, s {seifert_circles(n, adj)}, lam {a.lam}, width {a.width}')
    d = 0
    while time.time() - t0 < a.hours * 3600:
        d += 1
        cand = {}
        for key in beam:
            bn, badj = best[key]
            mvs = moves_of(bn, badj)
            rng.shuffle(mvs)
            for mv in mvs:
                r0 = insert_twist(bn, badj, mv[0], mv[1], mv[2], 4)
                if r0 is None:
                    continue
                k, b = simplify(*r0, mode='basic')
                if k > maxn:
                    continue
                ak = kkey(k, b)
                if ak is None:
                    continue
                if k <= 13:
                    name = known13(k, b)
                    if name:
                        chain = chain_to(key, parent, ((bn, badj), mv))
                        R = [dict(dir='forward', mode='global', seed=s0)] + \
                            [dict(dir='forward', mode='global', seed=s) for s in seeds_to(key, parent, wit)] + [None]
                        return chain, name, R
                mm = mfw(k, b)
                ck = (ak, mm)
                if ck in seen:
                    continue
                if ck not in cand or k < cand[ck][0]:
                    cand[ck] = (k, mm, key, (bn, badj), mv, r0)
        if not cand:
            log('no candidates'); break
        order = sorted(cand.items(), key=lambda kv: kv[1][0] + a.lam * kv[1][1] + rng.random() * a.noise)
        newbeam = []
        for ck, (k, mm, pkey, pdiag, mv, r0) in order[:a.width * 3]:
            seen.add(ck)
            sd = rng.randrange(10 ** 9)
            k2, b2 = _simplified(r0, 'global', sd)
            wit[ck] = sd
            best[ck] = (k2, b2)
            info[ck] = (k2, mm)
            parent[ck] = (pkey, pdiag, mv)
            if mm not in lowest or k2 < lowest[mm]:
                lowest[mm] = k2
            hit = None
            cores = []
            for t in range(a.alt + 1):
                if t == 0:
                    sd_t, X = sd, (k2, b2)
                else:
                    sd_t = rng.randrange(10 ** 9)
                    X = _simplified(r0, 'global', sd_t)
                    if X[0] > k2 + 2:
                        continue
                co = tait_core(*X)
                cores.append(co)
                sc = seifert_circles(*X)
                if co == 0 or sc <= 3:
                    hit = ('algebraic' if co == 0 else f'{sc} Seifert circles', X, sd_t)
                    break
            core = min(cores)
            if hit is None and DB is not None and DB.get(homfly_key(k2, b2)):
                hit = ('db ' + str(DB[homfly_key(k2, b2)]), (k2, b2), sd)
            if hit:
                log(f'*** HIT {hit[0]}: {hit[1][0]} crossings, mfw {mm}, depth {d}')
                with open(os.path.join(a.out, f'{a.tag}_hits.pkl'), 'ab') as f:
                    pickle.dump(dict(kind=hit[0], D=hit[1], seed=hit[2], pre_seed=s0, raw=r0,
                                     chain=chain_to(pkey, parent, (pdiag, mv)) if False else chain_to(ck, parent),
                                     seeds=[s0] + seeds_to(pkey, parent, wit)), f)
                if not a.keep_going:
                    return None, None, None
            coreinfo[ck] = core
            if k2 <= a.kpol:
                name = known13(k2, b2)
                if name:
                    chain = chain_to(ck, parent)
                    R = [dict(dir='forward', mode='global', seed=s0)] + \
                        [dict(dir='forward', mode='global', seed=s) for s in seeds_to(pkey, parent, wit)] + [None]
                    return chain, name, R
            sc = k2 + a.lam * mm + a.mu * core
            if a.look:
                la = k2 + 8
                for mv2 in moves_of(k2, b2):
                    r2 = insert_twist(k2, b2, mv2[0], mv2[1], mv2[2], 4)
                    if r2 is None:
                        continue
                    la = min(la, simplify(*r2, mode='basic')[0])
                lookinfo[ck] = la
                sc = (1 - a.look) * sc + a.look * (la + a.lam * mm + a.mu * core)
            newbeam.append((sc + rng.random() * a.noise, ck))
        for ck, _ in order[a.width * 3:]:
            seen.add(ck)
        beam = [ck for _, ck in sorted(newbeam)[:a.width]]
        bi = sorted(info[k] for k in beam)
        log(f'depth {d}: beam (n,mfw,core,look) {[info[k] + (coreinfo.get(k), lookinfo.get(k)) for k in beam[:8]]} min core {min(coreinfo.get(k, 99) for k in beam)} min mfw {min(x[1] for x in bi)} '
            f'lowest {dict(sorted(lowest.items()))} seen {len(seen)} {time.time() - t0:.0f}s')
        # front: for every mfw value, the 3 polished diagrams with fewest crossings, with chains
        front = []
        for mv_ in sorted(set(v[1] for v in info.values()))[:4]:
            ks = sorted((k for k in info if info[k][1] == mv_ and parent[k]), key=lambda k: info[k][0])[:3]
            for k in ks:
                front.append((info[k], best[k], chain_to(k, parent), [s0] + seeds_to(k, parent, wit)))
        with open(os.path.join(a.out, f'{a.tag}_front.pkl'), 'wb') as f:
            pickle.dump(front, f)
    return None, None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('K'); ap.add_argument('Q', type=int)
    ap.add_argument('--lam', type=float, default=4)
    ap.add_argument('--width', type=int, default=24)
    ap.add_argument('--hours', type=float, default=2)
    ap.add_argument('--extra', type=int, default=10)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--noise', type=float, default=2.5)
    ap.add_argument('--kpol', type=int, default=20)
    ap.add_argument('--mu', type=float, default=0)
    ap.add_argument('--look', type=float, default=0, help='weight of the one-move lookahead (min crossings of the children)')
    ap.add_argument('--alt', type=int, default=0)
    ap.add_argument('--db', default='')
    ap.add_argument('--keep-going', action='store_true')
    ap.add_argument('--resume', default='', help='FRONT.pkl:INDEX, start at a saved front diagram')
    ap.add_argument('--out', default='work/mfw')
    ap.add_argument('--tag', default='')
    ap.add_argument('--start', default='cable', help="'cable' or a pickle of (n, adj)")
    a = ap.parse_args()
    a.tag = a.tag or f'{a.K}_q{a.Q:+d}_lam{a.lam:g}_mu{a.mu:g}_s{a.seed}'
    os.makedirs(a.out, exist_ok=True)
    lf = open(os.path.join(a.out, a.tag + '.log'), 'a')

    def log(s):
        print(s, flush=True); lf.write(s + '\n'); lf.flush()
    pre, qq = prefix(a.K, a.Q)
    D = cable_diagram(a.K, qq)
    mid, midR = [], []
    if a.resume:
        p, idx = a.resume.rsplit(':', 1)
        _, D, mid, mseeds = pickle.load(open(p, 'rb'))[int(idx)]
        midR = [dict(dir='forward', mode='global', seed=x) for x in mseeds[1:]]
        log(f'resume from {a.resume}: {D[0]} crossings after {len(mid)} moves')
    chain, end, R = run(D, a, log, polished=bool(a.resume))
    if mid:
        R = [None] + midR + R[1:]
        chain = mid + chain
    if chain is None:
        log('unsolved'); return
    log(f'reached {end} after {len(chain)} moves; building the certificate')
    steps = [{'D': enc(*X), 'PD': pd_of(*X), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for X, mv in pre + chain]
    cert = dict(format=FORMAT, components=1, start={'cable': {'knot': a.K, 'q': a.Q}},
                end='unknot' if end == 'unknot' else {'known': end},
                description=f'(2,{a.Q})-cable of {a.K} to {end}', steps=steps)
    # witnesses for the steps after the prefix: R[0] polishes the cable diagram of q' onto chain[0][0]
    for i, w in enumerate(R[1:]):
        if w is not None:
            steps[len(pre) + i]['R'] = w
    with open(os.path.join(a.out, a.tag + '_chain.pkl'), 'wb') as f:
        pickle.dump((pre, chain, end, R), f)
    msgs = []
    ok, methods = check(cert, log=msgs.append, tries=200, record=True)
    for x in msgs:
        log(x)
    path = os.path.join(a.out, f'{a.K}_q{a.Q:+d}.json')
    save(cert, path)
    log(f'certificate {path}: {"OK" if ok else "CHECK FAILED"}')


if __name__ == '__main__':
    main()
