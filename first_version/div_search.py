"""Knot-level beam search for 4-moves in which every beam knot carries several diagrams.

usage: python3 div_search.py K Q [--div 3] [--lam 4] [--mu 0] [--width 12] [--hours 2] [--extra 10] [--seed 1]
                             [--noise 2.5] [--db DB.pkl] [--out work/div] [--tag TAG] [--resume FRONT.pkl:I]

table_search.search and mfw_search.py apply the 4-moves of a knot to one diagram only (the first polished diagram
found), so the 4-move neighbourhood they see is that of one diagram.  Here the raw result of a move is polished by
spherogram's global simplification with DIV recorded seeds; the distinct diagrams obtained (at most 2 crossings above
the smallest) all stay attached to the knot, and the moves of all of them are tried.  Every step of a chain therefore
starts at a diagram obtained from the raw result of the previous move with a recorded seed, as check.py requires.
Ranking: crossings + LAM * MFW + MU * (Tait core), plus a random term in [0, NOISE).  Targets as in multi_search.py
(the unknot and known knots; Conway algebraic diagrams, diagrams with <= 3 Seifert circles and knots of the
certificate database are saved as hits and end the search).
"""
import argparse, os, pickle, random, sys, time, warnings
warnings.filterwarnings('ignore')
from fm import insert_twist, simplify
from certlib import FORMAT, enc, pd_of, check, save, _simplified, canonical_code
from table_search import moves_of, kkey
from cable_search import prefix, known13
from cablelib import cable_diagram
from algebraic import tait_core
from trivial_db import homfly_key
from mfw_search import mfw, seifert_circles


def path(key, parent):
    """Nodes from the root to key: list of (node, index of its diagram used by the next step, move)."""
    out = []
    cur, idx, mv = key, None, None
    while True:
        out.append((cur, idx, mv))
        if parent[cur] is None:
            break
        pk, pidx, pmv = parent[cur]
        cur, idx, mv = pk, pidx, pmv
    out.reverse()
    return out          # [(root, i0, mv0), (n1, i1, mv1), ..., (key, None, None)]


def chain_and_seeds(key, parent, best, last=None):
    """Chain of (diagram, move) through the path to key (plus `last` = (index, move) at key), and the seeds:
    seeds[0] polishes the start, seeds[j] (j >= 1) polishes the raw result of move j-1 onto the j-th diagram."""
    p = path(key, parent)
    if last is not None:
        p[-1] = (key, last[0], last[1])
    else:
        p = p[:-1] + [(key, None, None)]
    chain, seeds = [], []
    for node, idx, mv in p:
        if idx is None:
            continue
        D, sd = best[node][idx]
        chain.append((D, mv))
        seeds.append(sd)
    return chain, seeds


def run(D, a, log, polished=False):
    rng = random.Random(a.seed)
    random.seed(a.seed)
    t0 = time.time()
    s0 = rng.randrange(10 ** 9)
    X = D if polished else _simplified(D, 'global', s0)
    m0 = mfw(*X)
    k0 = (kkey(*X), m0)
    best = {k0: [(X, s0)]}
    info = {k0: (X[0], m0)}
    parent = {k0: None}
    core = {k0: tait_core(*X)}
    beam, seen = [k0], {k0}
    maxn = X[0] + a.extra
    lowest = {}
    DB = pickle.load(open(a.db, 'rb')) if a.db else None
    log(f'start {X[0]} crossings, mfw {m0}, core {core[k0]}, div {a.div}, lam {a.lam}, mu {a.mu}, width {a.width}')
    d = 0
    while time.time() - t0 < a.hours * 3600:
        d += 1
        cand = {}
        for key in beam:
            for idx, (Y, _) in enumerate(best[key]):
                bn, badj = Y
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
                            chain, seeds = chain_and_seeds(key, parent, best, (idx, mv))
                            return chain, name, seeds + [None]
                    mm = mfw(k, b)
                    ck = (ak, mm)
                    if ck in seen:
                        continue
                    if ck not in cand or k < cand[ck][0]:
                        cand[ck] = (k, mm, key, idx, mv, r0)
        if not cand:
            log('no candidates'); break
        order = sorted(cand.items(), key=lambda kv: kv[1][0] + a.lam * kv[1][1] + rng.random() * a.noise)
        newbeam = []
        for ck, (k, mm, pkey, pidx, mv, r0) in order[:a.width * 3]:
            seen.add(ck)
            parent[ck] = (pkey, pidx, mv)
            diags, codes = [], set()
            for t in range(a.div):
                sd = rng.randrange(10 ** 9)
                Y = _simplified(r0, 'global', sd)
                c = (Y[0], canonical_code(*Y))
                if c not in codes:
                    codes.add(c); diags.append((Y, sd))
            m = min(Y[0] for Y, _ in diags)
            diags = sorted([x for x in diags if x[0][0] <= m + 2], key=lambda x: x[0][0])
            best[ck] = diags
            info[ck] = (m, mm)
            lowest[mm] = min(lowest.get(mm, 99), m)
            cores = []
            hit = None
            for i, (Y, sd) in enumerate(diags):
                co = tait_core(*Y)
                cores.append(co)
                sc = seifert_circles(*Y)
                if co == 0 or sc <= 3:
                    hit = ('algebraic' if co == 0 else f'{sc} Seifert circles', i)
                    break
                if Y[0] <= a.kpol:
                    name = known13(*Y)
                    if name:
                        chain, seeds = chain_and_seeds(pkey, parent, best, (pidx, mv))
                        # the last move's raw result polishes onto Y with seed sd; Y is the known knot
                        return chain, name, seeds + [dict(polish=sd)]
            core[ck] = min(cores)
            if hit is None and DB is not None:
                h = homfly_key(*diags[0][0])
                if h in DB:
                    hit = ('db ' + str(DB[h]), 0)
            if hit:
                log(f'*** HIT {hit[0]}: {diags[hit[1]][0][0]} crossings, mfw {mm}, depth {d}')
                chain, seeds = chain_and_seeds(pkey, parent, best, (pidx, mv))
                with open(os.path.join(a.out, f'{a.tag}_hits.pkl'), 'ab') as f:
                    pickle.dump(dict(kind=hit[0], D=diags[hit[1]][0], seed=diags[hit[1]][1], chain=chain,
                                     seeds=seeds), f)
                if not a.keep_going:
                    return None, None, None
            newbeam.append((m + a.lam * mm + a.mu * core[ck] + rng.random() * a.noise, ck))
        for ck, _ in order[a.width * 3:]:
            seen.add(ck)
        beam = [ck for _, ck in sorted(newbeam)[:a.width]]
        log(f'depth {d}: beam (n,mfw,core,#D) {[info[k] + (core[k], len(best[k])) for k in beam[:8]]} '
            f'lowest {dict(sorted(lowest.items()))} seen {len(seen)} {time.time() - t0:.0f}s')
        front = []
        for mv_ in sorted(set(v[1] for v in info.values()))[:4]:
            ks = sorted((k for k in info if info[k][1] == mv_ and parent[k]), key=lambda k: info[k][0])[:3]
            for k in ks:
                pk, pidx, pmv = parent[k]
                chain, seeds = chain_and_seeds(pk, parent, best, (pidx, pmv))
                front.append((info[k], best[k][0][0], chain, seeds + [best[k][0][1]]))
        with open(os.path.join(a.out, f'{a.tag}_front.pkl'), 'wb') as f:
            pickle.dump(front, f)
    return None, None, None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('K'); ap.add_argument('Q', type=int)
    ap.add_argument('--div', type=int, default=3)
    ap.add_argument('--lam', type=float, default=4)
    ap.add_argument('--mu', type=float, default=0)
    ap.add_argument('--width', type=int, default=12)
    ap.add_argument('--hours', type=float, default=2)
    ap.add_argument('--extra', type=int, default=10)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--noise', type=float, default=2.5)
    ap.add_argument('--kpol', type=int, default=20)
    ap.add_argument('--db', default='')
    ap.add_argument('--keep-going', action='store_true')
    ap.add_argument('--resume', default='')
    ap.add_argument('--out', default='work/div')
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    a.tag = a.tag or f'{a.K}_q{a.Q:+d}_div{a.div}_lam{a.lam:g}_s{a.seed}'
    os.makedirs(a.out, exist_ok=True)
    lf = open(os.path.join(a.out, a.tag + '.log'), 'a')

    def log(s):
        print(s, flush=True); lf.write(s + '\n'); lf.flush()
    pre, qq = prefix(a.K, a.Q)
    D = cable_diagram(a.K, qq)
    mid, mseeds = [], []
    if a.resume:
        p, i = a.resume.rsplit(':', 1)
        _, D, mid, mseeds = pickle.load(open(p, 'rb'))[int(i)]
        log(f'resume from {a.resume}: {D[0]} crossings after {len(mid)} moves')
    chain, end, seeds = run(D, a, log, polished=bool(a.resume))
    if chain is None:
        log('unsolved'); return
    # seeds: [polish of start, polish of move 1 result, ..., last]; with resume, the start is mid's end
    if mid:
        seeds = mseeds + seeds[1:]
        chain = mid + chain
    log(f'reached {end} after {len(chain)} moves; building the certificate')
    steps = [{'D': enc(*X), 'PD': pd_of(*X), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for X, mv in pre + chain]
    for j in range(1, len(chain)):
        steps[len(pre) + j - 1]['R'] = dict(dir='forward', mode='global', seed=seeds[j])
    cert = dict(format=FORMAT, components=1, start={'cable': {'knot': a.K, 'q': a.Q}},
                end='unknot' if end == 'unknot' else {'known': end},
                description=f'(2,{a.Q})-cable of {a.K} to {end}', steps=steps)
    with open(os.path.join(a.out, a.tag + '_chain.pkl'), 'wb') as f:
        pickle.dump((pre, chain, end, seeds), f)
    msgs = []
    ok, methods = check(cert, log=msgs.append, tries=200, record=True)
    for x in msgs:
        log(x)
    path_ = os.path.join(a.out, f'{a.K}_q{a.Q:+d}.json')
    save(cert, path_)
    log(f'certificate {path_}: {"OK" if ok else "CHECK FAILED"}')


if __name__ == '__main__':
    main()
