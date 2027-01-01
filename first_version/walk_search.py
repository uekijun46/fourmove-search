"""Self-avoiding random walk of 4-moves, without a score: one path, pushed as far as it goes.

usage: python3 walk_search.py K Q [--slack 1] [--hours 0.5] [--seed 1] [--out work/walk] [--start cable|braid:w,...]

At every step the walk moves to a child chosen uniformly at random among the never visited children (by Alexander
key) with at most record + slack crossings, where record is the fewest crossings seen so far; at a dead end the cap
is raised by up to 3 more crossings for that step, and only then does the walk step back.  A child of at most 13 crossings is tried against the targets of cable_search.py, and so is every
polished diagram of at most 20 crossings.  Polished diagrams are computed with recorded seeds, so a solution is a
certificate whose steps are replayed by check.py.  Progress: <out>/<tag>.log, state: <out>/<tag>.state (resumable).
"""
import argparse, os, pickle, random, sys, time, warnings
warnings.filterwarnings('ignore')
import spherogram
from fm import insert_twist, simplify, link_to_diag
from certlib import FORMAT, enc, pd_of, check, save, _simplified
from table_search import moves_of, kkey
from cable_search import prefix, known13
from cablelib import cable_diagram
from fm import faces


def longest_twist(n, adj):
    """Number of crossings in the longest twist region (chain of bigons)."""
    if n == 0:
        return 0
    par = list(range(n))
    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for fc in faces(n, adj):
        if len(fc) == 2 and fc[0][0] != fc[1][0]:
            par[f(fc[0][0])] = f(fc[1][0])
    cnt = {}
    for x in range(n):
        cnt[f(x)] = cnt.get(f(x), 0) + 1
    return max(cnt.values())


def children(D):
    out = []
    for mv in moves_of(*D):
        raw = insert_twist(*D, mv[0], mv[1], mv[2], 4)
        if raw is None:
            continue
        k, b = simplify(*raw, mode='basic')
        key = kkey(k, b)
        if key is not None:
            out.append((k, key, mv, raw, (k, b)))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('K'); ap.add_argument('q', type=int)
    ap.add_argument('--slack', type=int, default=1)
    ap.add_argument('--hours', type=float, default=0.5)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--out', default='work/walk')
    ap.add_argument('--prefer-twist', action='store_true',
                    help='polish every child within reach and prefer children with a twist region of length >= 3')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tag = f'{a.K}_q{a.q:+d}_s{a.seed}' + ('_tw' if a.prefer_twist else '')
    stp, logp = os.path.join(a.out, tag + '.state'), os.path.join(a.out, tag + '.log')
    pre, qq = prefix(a.K, a.q)
    if os.path.exists(stp):
        S = pickle.load(open(stp, 'rb'))
    else:
        D0 = cable_diagram(a.K, qq)
        S = dict(path=[(D0, None, None)], visited={kkey(*D0)}, record=D0[0], steps=0, back=0)
    rng = random.Random(a.seed * 7919 + S['steps'])
    log = open(logp, 'a')
    t_end = time.time() + a.hours * 3600

    def finish(end, last_mv):
        full = [(Dg, mv) for Dg, mv in pre] + [(S['path'][i][0], S['path'][i + 1][1]) for i in range(len(S['path']) - 1)]
        seeds = [None] * len(pre) + [dict(dir='forward', mode='global', seed=S['path'][i + 1][2])
                                     for i in range(len(S['path']) - 1)]
        if last_mv is not None:
            full.append((S['path'][-1][0], last_mv)); seeds.append(None)
        else:
            seeds[-1] = None          # the last polished diagram is the end itself
        steps = [{'D': enc(*Dg), 'PD': pd_of(*Dg), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for Dg, mv in full]
        for st, w in zip(steps, seeds):
            if w is not None:
                st['R'] = w
        cert = dict(format=FORMAT, components=1, start={'cable': {'knot': a.K, 'q': a.q}},
                    end='unknot' if end == 'unknot' else {'known': end},
                    description=f'(2,{a.q})-cable of {a.K} to {end} (walk_search)', steps=steps)
        save(cert, os.path.join(a.out, tag + '_unchecked.json'))
        msgs = []
        ok, _ = check(cert, log=msgs.append, tries=200, record=True)
        save(cert, os.path.join(a.out, tag + ('.json' if ok else '_failed.json')))
        log.write(f'SOLVED after {S["steps"]} steps: {len(full)} moves to {end}, check {ok}\n' + '\n'.join(msgs) + '\n')
        log.flush(); print('SOLVED', end, len(full), ok, flush=True)

    while time.time() < t_end:
        D = S['path'][-1][0]
        kids = [c for c in children(D) if c[1] not in S['visited']]
        for k, key, mv, raw, Db in kids:
            if k <= 13:
                name = known13(*Db)
                if name:
                    finish(name, mv); pickle.dump(S, open(stp, 'wb')); return
        choice = None
        for extra in range(4):                # at a dead end, allow a little more height before stepping back
            cap = S['record'] + a.slack + extra
            cand = [c for c in kids if c[0] <= cap + 4]
            rng.shuffle(cand)
            if a.prefer_twist:                # polish all; lower than the record first, then a twist region >= 3
                pol = []
                for k, key, mv, raw, Db in cand:
                    sd = rng.randrange(10 ** 9)
                    P = _simplified(raw, 'global', sd)
                    if P[0] <= cap:
                        pol.append((P[0], key, mv, sd, P, longest_twist(*P)))
                if pol:
                    low = [c for c in pol if c[0] < S['record']]
                    tw = [c for c in pol if c[5] >= 3]
                    if tw:
                        S['tw3'] = S.get('tw3', 0) + 1
                    pick = min(low, key=lambda c: c[0]) if low else (rng.choice(tw) if tw else rng.choice(pol))
                    choice = pick[:5]
                    break
                continue
            for k, key, mv, raw, Db in cand:  # polish in random order; take the first child within the cap
                sd = rng.randrange(10 ** 9)
                P = _simplified(raw, 'global', sd)
                if P[0] <= cap:
                    choice = (P[0], key, mv, sd, P)
                    break
            if choice is not None:
                break
        S['steps'] += 1
        if choice is None:
            S['back'] += 1
            if len(S['path']) > 1:
                S['path'].pop()
        else:
            k, key, mv, sd, P = choice
            S['visited'].add(key); S['visited'].add(kkey(*P))
            S['path'].append((P, mv, sd))
            if P[0] < S['record']:
                S['record'] = P[0]
                log.write(f'step {S["steps"]}: new record {P[0]} (path {len(S["path"]) - 1})\n'); log.flush()
            if P[0] <= 20:
                name = known13(*P)
                if name:
                    finish(name, None); pickle.dump(S, open(stp, 'wb')); return
        if S['steps'] % 10 == 0:
            log.write(f'step {S["steps"]}: path {len(S["path"]) - 1}, here {S["path"][-1][0][0]}x, record {S["record"]}, '
                      f'visited {len(S["visited"])}, backtracks {S["back"]}, steps with a twist >= 3 option {S.get("tw3", 0)}\n'); log.flush()
            tmp = stp + '.tmp'; pickle.dump(S, open(tmp, 'wb')); os.replace(tmp, stp)
    pickle.dump(S, open(stp, 'wb'))


if __name__ == '__main__':
    main()
