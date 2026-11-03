"""Iterated beam search with restarts from the lowest diagrams found ("descent"), for the (2,q)-cable of one knot.

usage: python3 descent_search.py K Q [--rounds 1000] [--round-budget 600] [--width 24] [--extra 12] [--pool 40]
                                 [--seed 1] [--out work/descent] [--hours 1.9]

Each round runs table_search.search (witness=True, polish_start=False) from one diagram of a pool and adds the
lowest diagrams of its beam (frontier) to the pool, each with its full chain of 4-moves from the cable.  The root of a
round is drawn from the diagrams of the pool with the fewest crossings (ties at random), so the search keeps
restarting from the record lows instead of spreading over one large beam.  Targets: as in cable_search.py (knots of
at most 12 crossings, certified 13-crossing knots).  State is pickled to <out>/K_qQ.state after every round and the
run resumes from it; progress goes to <out>/K_qQ.log.  A solution is written as <out>/K_qQ.json and checked.
"""
import argparse, os, pickle, random, sys, time, warnings
warnings.filterwarnings('ignore')
from cablelib import cable_diagram
from cable_search import prefix, known13
from certlib import FORMAT, enc, pd_of, check, save
from table_search import search, kkey


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('K'); ap.add_argument('q', type=int)
    ap.add_argument('--rounds', type=int, default=1000)
    ap.add_argument('--round-budget', type=float, default=600)
    ap.add_argument('--width', type=int, default=24)
    ap.add_argument('--extra', type=int, default=12)
    ap.add_argument('--pool', type=int, default=40)
    ap.add_argument('--frontier', type=int, default=8)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--hours', type=float, default=1.9)
    ap.add_argument('--out', default='work/descent')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    tag = f'{a.K}_q{a.q:+d}'
    stp, logp = os.path.join(a.out, tag + '.state'), os.path.join(a.out, tag + '.log')
    pre, qq = prefix(a.K, a.q)
    D0 = cable_diagram(a.K, qq)
    if os.path.exists(stp):
        S = pickle.load(open(stp, 'rb'))
    else:
        S = dict(pool=[(D0[0], D0, [], [])], keys={kkey(*D0)}, round=0, record=D0[0], history=[])
    rng = random.Random(a.seed * 1000003 + S['round'])
    t_end = time.time() + a.hours * 3600
    log = open(logp, 'a')
    while S['round'] < a.rounds and time.time() < t_end:
        pool = sorted(S['pool'], key=lambda e: e[0])
        low = pool[0][0]
        cands = [e for e in pool if e[0] <= low + 1]
        n, D, chain0, seeds0 = rng.choice(cands)
        seed = a.seed * 100000 + S['round']
        budget = min(a.round_budget, max(30, t_end - time.time()))
        chain, end, st = search(D, a.width, 100000, budget, a.extra, seed, known=known13, kmax=13, kpol=20,
                                level=False, witness=True, polish_start=False, frontier=a.frontier)
        S['round'] += 1
        if chain is not None:
            R = st['R']
            full = [(Dg, mv) for Dg, mv in pre] + chain0 + chain
            wits = [None] * len(pre) + [dict(dir='forward', mode='global', seed=s) for s in seeds0] + R[1:]
            steps = [{'D': enc(*Dg), 'PD': pd_of(*Dg), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for Dg, mv in full]
            for stp_, w in zip(steps, wits):
                if w is not None:
                    stp_['R'] = w
            cert = dict(format=FORMAT, components=1, start={'cable': {'knot': a.K, 'q': a.q}},
                        end='unknot' if end == 'unknot' else {'known': end},
                        description=f'(2,{a.q})-cable of {a.K} to {end} (descent_search)', steps=steps)
            save(cert, os.path.join(a.out, tag + '_unchecked.json'))
            msgs = []
            ok, methods = check(cert, log=msgs.append, tries=200, record=True)
            save(cert, os.path.join(a.out, tag + ('.json' if ok else '_failed.json')))
            log.write(f'round {S["round"]}: SOLVED to {end}, {len(full)} moves, check {ok}\n' + '\n'.join(msgs) + '\n')
            log.flush()
            print('SOLVED', end, len(full), ok, flush=True)
            pickle.dump(S, open(stp, 'wb'))
            return
        new = 0
        for k, Df, ch, sd in st.get('frontier', []):
            key = kkey(*Df)
            if key in S['keys']:
                continue
            S['keys'].add(key)
            S['pool'].append((k, Df, chain0 + ch, seeds0 + sd))
            new += 1
        S['pool'] = sorted(S['pool'], key=lambda e: (e[0], rng.random()))[:a.pool]
        S['record'] = min(S['record'], S['pool'][0][0])
        S['history'].append((S['round'], n, len(chain0), S['pool'][0][0], st['seen']))
        msg = (f'round {S["round"]}: root {n}x (chain {len(chain0)}), seen {st["seen"]}, new {new}, '
               f'pool lows {[e[0] for e in S["pool"][:8]]}, record {S["record"]}')
        log.write(msg + '\n'); log.flush(); print(msg, flush=True)
        tmp = stp + '.tmp'
        pickle.dump(S, open(tmp, 'wb')); os.replace(tmp, stp)


if __name__ == '__main__':
    main()
