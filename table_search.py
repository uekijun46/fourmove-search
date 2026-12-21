"""4-move search over a knot table: reduce every knot to a known knot of at most 12 crossings (or the unknot).

usage: python3 table_search.py [--crossings 13] [--shard I/N] [--workers W] [--width 12] [--depth 6]
                               [--budget 60] [--extra 10] [--tries 200] [--pass NAME] [--only K13a1,K13n5]
                               [--seed 1000] [--out DIR] [--target-max M]

For each knot of the table (SnapPy's HTLinkExteriors, one diagram per knot type; mirror images need no separate
treatment, since the mirror image of a 4-move is a 4-move), a knot-level beam search (as in kbeam.py) looks for a
sequence of 4-moves reaching
  - a prime knot of at most 12 crossings, identified by SnapPy (these are 4-move trivial by
    Dabkowski-Jablan-Khan-Sahi), or
  - the unknot.
A solution is written as a fourmove-cert/2 certificate results/<crossings>/<knot>.json, checked with certlib.check
(with Reidemeister witnesses recorded).  Every attempt, solved or not, is appended to results/<crossings>/log.tsv;
a knot with a line for the same pass is skipped on restart, so the run is resumable.  Knots are distributed over
shards by their index in the table modulo N.

With --target-max M the search ends only at the unknot or at a prime knot of at most M crossings, recorded by its
Hoste-Thistlethwaite name (K8a11, ...).  Running --crossings c --target-max c-1 for c = 3, ..., 12 gives certificates
for all prime knots of at most 12 crossings that do not rely on Dabkowski-Jablan-Khan-Sahi: every certificate ends
at the unknot or at a knot of fewer crossings (check_tables.py verifies this structure).
"""
import argparse, cmath, json, os, random, re, sys, time, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
import snappy, spherogram
from fm import insert_twist, simplify, faces, diag_to_link, link_to_diag
from alex import alex_abs
from certlib import FORMAT, enc, pd_of, check, save

TABLE = re.compile(r'^(?:K(\d+)[an]\d+|(\d+)_\d+)$')   # not census names such as K10_1398 or 11_544
ROOTS = [cmath.exp(2j * cmath.pi * k / m) for (k, m) in
         [(1, 4), (1, 3), (1, 5), (2, 5), (1, 6), (1, 7), (2, 7), (1, 8), (3, 8)]]


def kkey(n, adj):
    v = []
    for z in ROOTS:
        a = alex_abs(n, adj, z)
        if a is None:
            return None
        v.append(round(a, 4))
    return (n == 0,) + tuple(v)


def known_small(n, adj):
    """Name of a prime knot of <= 12 crossings with the same exterior, 'unknot', or None."""
    if n == 0:
        return 'unknot'
    if n > 24:
        return None
    try:
        ids = [x.name() for x in diag_to_link(n, adj).exterior().identify()]
    except Exception:
        return None
    for x in ids:
        m = TABLE.match(x)                 # Hoste-Thistlethwaite names K11a1 ... K12n888, Rolfsen names 3_1 ... 10_165
        if m and (m.group(1) and int(m.group(1)) in (11, 12) or m.group(2) and int(m.group(2)) <= 10):
            return x
    return None


HT = re.compile(r'^K(\d+)[an]\d+$')


def known_upto(m):
    """known(n, adj) for search(): 'unknot', or the Hoste-Thistlethwaite name of a prime knot of at most m crossings
    with the same exterior (SnapPy identify; the certificate check then decides the step by Reidemeister moves)."""
    def known(n, adj):
        if n == 0:
            return 'unknot'
        if n > 24 or m < 3:
            return None
        try:
            ids = [x.name() for x in diag_to_link(n, adj).exterior().identify()]
        except Exception:
            return None
        for x in ids:
            h = HT.match(x)
            if h and int(h.group(1)) <= m:
                return x
        return None
    return known


def moves_of(n, adj):
    out = []
    for f in faces(n, adj):
        for a in range(len(f)):
            for b in range(a + 1, len(f)):
                for s in (1, -1):
                    out.append((f[a], f[b], s))
    return out


def child(n, adj, mv, level=True):
    r = insert_twist(n, adj, mv[0], mv[1], mv[2], 4)
    if r is None:
        return None
    k, b = simplify(*r, mode='basic')
    if level:
        k, b = simplify(k, b, mode='level')
    return k, b


_VOL = {}


def volume(n, adj):
    """Hyperbolic volume of the exterior (30 if no positively oriented solution is found, e.g. for satellites);
    cached by diagram."""
    key = (n, tuple(sorted(adj.items())))
    if key not in _VOL:
        v = 30.0
        try:
            M = diag_to_link(n, adj).exterior()
            for _ in range(6):
                if M.solution_type() == 'all tetrahedra positively oriented':
                    v = float(M.volume())
                    break
                M.randomize()
        except Exception:
            pass
        if len(_VOL) > 200000:
            _VOL.clear()
        _VOL[key] = v
    return _VOL[key]


def search(D, width, depth, budget, extra, seed, known=None, kmax=12, log=None, kpol=None, level=True, vscore=None, noise=2.5,
           witness=False, polish_start=True, frontier=0):
    """Knot-level beam search from diagram D.  Returns (chain, end_name, stats) or (None, None, stats);
    chain = [(diagram, move), ...] with each move applied to its diagram.  known(k, b) is tried on every child with at
    most kmax crossings and, if kpol is given, on every polished beam diagram with at most kpol crossings.  With
    level=False the children are simplified by spherogram's basic simplification only (much faster; the beam diagrams
    are still polished by the global simplification).  With vscore = beta the beam is ranked by
    crossings + beta * (hyperbolic volume) instead of crossings (30 for non-hyperbolic results).  The ranking adds
    a uniform random term in [0, noise).  With witness=True every polished diagram is computed by
    certlib._simplified(raw result of the move, 'global', s) with a recorded seed s, and stats['R'] holds the
    Reidemeister witnesses (stats['R'][0] for the start, stats['R'][i] for step i), so that the checker replays them
    instead of searching.  With polish_start=False the search starts at D itself (D must already be polished).
    With frontier=F > 0, a failed search also returns stats['frontier']: the F polished diagrams with fewest
    crossings (distinct Alexander keys), each as (crossings, diagram, chain, seeds) with the chain from D and, if
    witness=True, the polishing seed of every step of the chain."""
    known = known or known_small
    rng = random.Random(seed)
    random.seed(seed)
    t0 = time.time()
    if witness:
        from certlib import _simplified
        s0 = rng.randrange(10 ** 9)
        n, adj = _simplified(D, 'global', s0) if polish_start else D
        wit = {}
    else:
        n, adj = simplify(*D, mode='global') if polish_start else D
    k0 = kkey(n, adj)
    best = {k0: (n, adj)}
    parent = {k0: None}
    beam = [k0]
    seen = {k0}
    maxn = n + extra
    peak = n
    reached = 0
    for d in range(depth):
        cand = {}
        for key in beam:
            bn, badj = best[key]
            mvs = moves_of(bn, badj)
            rng.shuffle(mvs)
            for mv in mvs:
                if time.time() - t0 > budget:
                    break
                raw = insert_twist(bn, badj, mv[0], mv[1], mv[2], 4) if witness else None
                r = child(bn, badj, mv, level)
                if r is None:
                    continue
                k, b = r
                if k > maxn:
                    continue
                ck = kkey(k, b)
                if ck is None:
                    continue
                if ck in seen:
                    continue
                if ck not in cand or k < cand[ck][0]:
                    cand[ck] = (k, b, key, (bn, badj), mv, raw)
                if k <= kmax:                     # check small results at once
                    name = known(k, b)
                    if name:
                        chain = [((bn, badj), mv)]
                        cur = key
                        while parent[cur]:
                            pk, pdiag, mv0 = parent[cur]
                            chain.append((pdiag, mv0))
                            cur = pk
                        chain.reverse()
                        peak = max(peak, max(x[0][0] for x in chain) + 4)
                        st = dict(depth=d + 1, seen=len(seen), peak=peak, sec=time.time() - t0)
                        if witness:
                            st['R'] = _chain_wit(key, parent, wit, s0)
                        return chain, name, st
        reached = d + 1
        if not cand or time.time() - t0 > budget:
            break
        order = sorted(cand.items(), key=lambda kv: kv[1][0] + rng.random() * noise)
        beam = []
        for key, (k, b, pkey, pdiag, mv, raw) in order[:width * 3]:
            seen.add(key)
            if witness:
                sd = rng.randrange(10 ** 9)
                k2, b2 = _simplified(raw, 'global', sd)
                wit[key] = sd
            else:
                k2, b2 = simplify(k, b, mode='global')
            best[key] = (k2, b2)          # fixed once set: moves of later steps refer to this diagram
            parent[key] = (pkey, pdiag, mv)
            peak = max(peak, k + 4)
            sc = k2 + (vscore * volume(k2, b2) if vscore else 0)
            beam.append((sc + rng.random() * noise, key))
            if kpol is not None and k2 <= kpol:
                name = known(k2, b2)
                if name:
                    chain = []
                    cur = key
                    while parent[cur]:
                        pk, pdiag, mv0 = parent[cur]
                        chain.append((pdiag, mv0))
                        cur = pk
                    chain.reverse()
                    st = dict(depth=d + 1, seen=len(seen), peak=peak, sec=time.time() - t0)
                    if witness:
                        st['R'] = _chain_wit(parent[key][0], parent, wit, s0)
                    return chain, name, st
        for key, _ in order[width * 3:]:
            seen.add(key)
        beam = [key for _, key in sorted(beam)[:width]]
        if log:
            log(f'depth {d + 1}: beam {[(best[k][0], round(volume(*best[k]), 1)) if vscore else best[k][0] for k in beam[:6]]} seen {len(seen)} {time.time() - t0:.0f}s')
    st = dict(depth=reached, seen=len(seen), peak=peak, sec=time.time() - t0)
    if frontier:
        fr = []
        for key in sorted((k for k in best if parent[k]), key=lambda k: (best[k][0], rng.random()))[:frontier]:
            chain, seeds, cur = [], [], key
            while parent[cur]:
                pk, pdiag, mv0 = parent[cur]
                chain.append((pdiag, mv0)); seeds.append(wit[cur] if witness else None)
                cur = pk
            chain.reverse(); seeds.reverse()
            fr.append((best[key][0], best[key], chain, seeds))
        st['frontier'] = fr
    return None, None, st


def _chain_wit(key, parent, wit, s0):
    """Witnesses for a chain through the beam diagrams up to `key` followed by one last step to the end:
    [start witness, step 1, ..., None].  The step leading to a beam diagram replays
    certlib._simplified(raw result, 'global', seed); the last step is checked against the end by the checker."""
    seeds = []
    cur = key
    while parent[cur]:
        seeds.append(wit[cur])
        cur = parent[cur][0]
    seeds.reverse()
    out = [dict(dir='forward', mode='global', seed=s0)] + [dict(dir='forward', mode='global', seed=s) for s in seeds]
    return out + [None]


def certificate(name, chain, end, tries):
    """Build a fourmove-cert/2 certificate.  D_{i+1} is the stored diagram of the next step, so the steps must be
    consecutive: chain[i+1][0] is (a polished form of) the result of chain[i]."""
    steps = [{'D': enc(*D), 'PD': pd_of(*D), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for D, mv in chain]
    cert = dict(format=FORMAT, components=1, start={'name': name},
                end='unknot' if end == 'unknot' else {'known': end},
                description=f'{name} to {end}', steps=steps)
    msgs = []
    ok, methods = check(cert, log=msgs.append, tries=tries, record=True)
    return cert, ok, methods, msgs


def work(args):
    name, opts, seed = args
    D = link_to_diag(spherogram.Link(name))
    tm = opts.get('tmax')
    if tm is None:
        chain, end, st = search(D, opts['width'], opts['depth'], opts['budget'], opts['extra'], seed)
    else:
        chain, end, st = search(D, opts['width'], opts['depth'], opts['budget'], opts['extra'], seed,
                                known=known_upto(tm), kmax=max(tm, 0))
    if chain is None:
        return dict(name=name, status='unsolved', **st)
    cert, ok, methods, msgs = certificate(name, chain, end, opts['tries'])
    weak = [s for s, h in methods if not h.startswith('Reidemeister')]
    return dict(name=name, status='solved' if ok else 'check_failed', end=end, moves=len(chain),
                weak=weak, cert=cert, msgs=msgs if not ok else [], **st)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--crossings', type=int, default=13)
    ap.add_argument('--shard', default='0/1')
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    ap.add_argument('--width', type=int, default=12)
    ap.add_argument('--depth', type=int, default=6)
    ap.add_argument('--budget', type=float, default=60)
    ap.add_argument('--extra', type=int, default=10)
    ap.add_argument('--tries', type=int, default=200)
    ap.add_argument('--pass', dest='passname', default='p1')
    ap.add_argument('--only', default='')
    ap.add_argument('--seed', type=int, default=1000, help='random seed of the first knot (the k-th knot gets SEED+k)')
    ap.add_argument('--out', default='', help='output folder (default results/<crossings>)')
    ap.add_argument('--target-max', type=int, default=None,
                    help='end only at the unknot or at a prime knot of at most this many crossings (Hoste-Thistlethwaite name)')
    a = ap.parse_args()
    out = a.out or f'results/{a.crossings}'
    os.makedirs(out, exist_ok=True)
    logp = os.path.join(out, 'log.tsv')
    done = set()
    solved = set()
    if os.path.exists(logp):
        for line in open(logp):
            f = line.rstrip('\n').split('\t')
            if len(f) > 2:
                if f[1] == a.passname:
                    done.add(f[0])
                if f[2] == 'solved':
                    solved.add(f[0])
    T = snappy.HTLinkExteriors(knots_vs_links='knots', crossings=a.crossings)
    names = [M.name() for M in T]
    i, N = map(int, a.shard.split('/'))
    todo = [nm for k, nm in enumerate(names) if k % N == i]
    if a.only:
        todo = a.only.split(',')
    todo = [nm for nm in todo if nm not in done and nm not in solved]
    print(f'{len(todo)} knots to do in shard {a.shard}, pass {a.passname}', flush=True)
    opts = dict(width=a.width, depth=a.depth, budget=a.budget, extra=a.extra, tries=a.tries, tmax=a.target_max)
    t0 = time.time()
    cnt = {'solved': 0, 'unsolved': 0, 'check_failed': 0}
    with Pool(a.workers) as pool:
        for r in pool.imap_unordered(work, [(nm, opts, a.seed + k) for k, nm in enumerate(todo)]):
            cnt[r['status']] += 1
            if 'cert' in r:
                save(r['cert'], os.path.join(out, r['name'] + '.json'))
            with open(logp, 'a') as f:
                f.write('\t'.join(map(str, [r['name'], a.passname, r['status'], r.get('end', ''), r.get('moves', ''),
                                            r['depth'], r['peak'], r['seen'], f"{r['sec']:.1f}",
                                            ','.join(map(str, r.get('weak', [])))])) + '\n')
            if r['status'] == 'check_failed':
                print('CHECK FAILED', r['name'], r['msgs'][-3:], flush=True)
            tot = sum(cnt.values())
            if tot % 25 == 0 or tot == len(todo):
                el = time.time() - t0
                print(f'[{el:7.0f}s] {tot}/{len(todo)} {cnt}  ({el / tot:.1f}s per knot)', flush=True)


if __name__ == '__main__':
    main()
