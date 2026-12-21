"""Beam search for the relative reduction of relcable.py: 4-moves between two edges of K only, on
Lambda = C_{2,q}(U) u c u m, until c bounds a disk meeting K in at most 2 points (diagrammatic criterion).

usage: python3 rel_search.py Q SEED WIDTH BUDGET OUTDIR [WSCORE]
"""
import os, sys, time, random, pickle, warnings
warnings.filterwarnings('ignore')
from fm import insert_twist, simplify, faces, diag_to_link
from relcable import build_lambda, roles, strands, delete_component, disk_bound
from table_search import kkey
from certlib import _simplified, enc


def c_pattern(n, adj, cmp, K, c):
    """Over/under sequence of c at its crossings with K, in order along c; None if c has self-crossings."""
    start = next(d for d in sorted(adj) if cmp[d] == c)
    seq = []
    d = start
    seen = set()
    while True:
        cr, i = d
        if cr in seen and False:
            pass
        other = cmp[(cr, (i + 1) % 4)]
        if other == c:
            return None                                  # self-crossing of c
        if other == K:
            seq.append('U' if i % 2 == 0 else 'O')      # c through slots 0,2 is under
        o = (cr, (i + 2) % 4)
        d = adj[o]
        if d == start:
            break
    return seq


def blocks(seq):
    """For a cyclic O/U sequence with exactly one O-block and one U-block: min(len O, len U); else None."""
    if not seq:
        return 0
    s = ''.join(seq)
    changes = sum(1 for i in range(len(s)) if s[i] != s[i - 1])
    if changes == 0:
        return 0                                         # all over or all under: c splits off
    if changes == 2:
        return min(s.count('O'), s.count('U'))
    return None


def measure(D):
    """(cmp, K, c, m, b, x): b = disk_bound for c after deleting m (None if c has self-crossings),
    x = number of crossings of c with K."""
    r = roles(*D)
    if r is None:
        return None
    cmp, K, c, m = r
    x = sum(1 for cr in range(D[0]) if {cmp[(cr, 0)], cmp[(cr, 1)]} == {K, c})
    E = delete_component(*D, cmp, m)
    idx = delete_component.idx
    cd = next(d for d in sorted(D[1]) if cmp[d] == c and d[0] in idx)
    kd = next(d for d in sorted(D[1]) if cmp[d] == K and d[0] in idx)
    ce, _ = strands(*E)
    b = disk_bound(*E, ce, ce[(idx[kd[0]], kd[1])], ce[(idx[cd[0]], cd[1])])
    return cmp, K, c, m, b, x


def key(D, cmp, K, c, m):
    E = delete_component(*D, cmp, {c, m})              # the knot K alone
    kk = kkey(*E) if E[0] else (True,)
    try:
        v = round(float(diag_to_link(*D).exterior().volume()), 4)
    except Exception:
        v = None
    return (kk, v)


def moves(D, cmp, K):
    out = []
    for f in faces(*D):
        ks = [x for x in f if cmp[x] == K]
        for a in range(len(ks)):
            for b in range(a + 1, len(ks)):
                for s in (1, -1):
                    out.append((ks[a], ks[b], s))
    return out


def main():
    q, seed, width, budget, out = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    wscore = float(sys.argv[6]) if len(sys.argv) > 6 else 3.0
    os.makedirs(out, exist_ok=True)
    tag = f'rel_q{q}_s{seed}'
    logf = open(os.path.join(out, tag + '.log'), 'a')

    def log(s):
        logf.write(s + '\n'); logf.flush()
    rng = random.Random(seed)
    D0, wU = build_lambda(q)
    P0, s0 = simplify(*D0, mode='basic'), -1
    mm = measure(P0)
    log(f'start {D0[0]} -> {P0[0]} crossings, measure {mm[4:] if mm else None}')
    nodes = {0: (P0, None, None, s0)}
    beam = [0]
    seen = set()
    nid = 1
    t0 = time.time()
    depth = 0
    best = (99, 99)

    def score(D, b, x):
        return D[0] + wscore * (b if b is not None else x / 2) + 0.7 * x
    while time.time() - t0 < budget:
        depth += 1
        cand = {}
        for pid in beam:
            P = nodes[pid][0]
            r = measure(P)
            if r is None:
                continue
            cmp, K, c, m, b, x = r
            for mv in moves(P, cmp, K):
                R = insert_twist(*P, mv[0], mv[1], mv[2], 4)
                if R is None:
                    continue
                C = simplify(*R, mode='basic')
                mc = measure(C)
                if mc is None:
                    continue
                ccmp, cK, cc, cm, cb, cx = mc
                if cb is not None and cb <= 2:
                    log(f'SUCCESS depth {depth}: blocks {cb}, c-K crossings {cx}')
                    chain = [(R, mv, pid)]
                    pickle.dump(dict(nodes={k: (enc(*v[0]), v[1], v[2], v[3]) for k, v in nodes.items()},
                                     last=(enc(*P), mv, pid, enc(*C)), q=q, seed=seed),
                                open(os.path.join(out, tag + '.success.pkl'), 'wb'))
                    return
                k = key(C, ccmp, cK, cc, cm)
                if k in seen:
                    continue
                sc = score(C, cb, cx)
                if k not in cand or sc < cand[k][0]:
                    cand[k] = (sc, pid, mv)
            if time.time() - t0 > budget:
                break
        order = sorted(cand.items(), key=lambda kv: kv[1][0] + rng.random() * 2.5)
        nb = []
        for k, (sc, pid, mv) in order[:width * 3]:
            seen.add(k)
            P = nodes[pid][0]
            R = insert_twist(*P, mv[0], mv[1], mv[2], 4)
            Q, s, mq = None, None, None
            for _ in range(6):
                s1 = rng.randrange(10 ** 9)
                Q1 = _simplified(R, 'global', s1)
                m1 = measure(Q1)
                if m1 is not None and m1[4] is not None and (Q is None or Q1[0] < Q[0]):
                    Q, s, mq = Q1, s1, m1
            if Q is None:
                Q, s = simplify(*R, mode='basic'), -1
                mq = measure(Q)
            if mq is None:
                continue
            if mq[4] is not None and mq[4] <= 2:
                log(f'SUCCESS (polished) depth {depth}')
                nodes[nid] = (Q, pid, mv, s)
                pickle.dump(dict(nodes={kk: (enc(*v[0]), v[1], v[2], v[3]) for kk, v in nodes.items()}, final=nid,
                                 q=q, seed=seed), open(os.path.join(out, tag + '.success.pkl'), 'wb'))
                return
            nodes[nid] = (Q, pid, mv, s)
            nb.append((score(Q, mq[4], mq[5]) + rng.random() * 2.5, nid))
            best = min(best, (mq[4] if mq[4] is not None else 99, Q[0]))
            nid += 1
        for k, _ in order[width * 3:]:
            seen.add(k)
        beam = [i for _, i in sorted(nb)[:width]]
        keep = set(beam)
        # keep ancestors for chain reconstruction: store parents only (diagram of non-beam nodes dropped)
        for i in list(nodes):
            if i not in keep and nodes[i][0] is not None:
                nodes[i] = (None,) + nodes[i][1:] if False else nodes[i]
        info = [(nodes[i][0][0], measure(nodes[i][0])[4]) for i in beam[:6]]
        log(f'depth {depth} beam {info} seen {len(seen)} best(block,cr) {best} {time.time() - t0:.0f}s')
    log('budget exhausted')


if __name__ == '__main__':
    main()
