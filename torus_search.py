"""4-move search for torus knots T(p,q) (2 <= p < q, gcd(p,q) = 1), starting from the closed braid (s1...s_{p-1})^q.

usage: python3 torus_search.py [--max-crossings 40] [--minp 4] [--workers W] [--width 24] [--budget 300]
                               [--pass NAME] [--seed 1000] [--out results/torus]

T(2,q) are 2-bridge and T(3,q) are closed 3-braids, hence 4-move trivial by Przytycki; the default --minp 4 skips
them.  The knot-level beam search (table_search.search) looks for 4-moves to a knot of at most 12 crossings, the
unknot, or a 13-crossing knot with a certificate in results/13/.  Output: <out>/T_p_q.json (fourmove-cert/2, start
{"braid": word}) and <out>/log.tsv (p, q, pass, status, end, moves, start crossings, depth, seen, seconds, weak);
resumable.
"""
import argparse, math, os, sys, time, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
import spherogram
from fm import link_to_diag
from certlib import FORMAT, enc, pd_of, check, save
from table_search import search
from cable_search import known13


def word(p, q):
    return list(range(1, p)) * q


def work(args):
    p, q, opts, seed = args
    t0 = time.time()
    D = link_to_diag(spherogram.Link(braid_closure=word(p, q)))
    chain, end, st = search(D, opts['width'], 100000, opts['budget'], 12, seed, known=known13, kmax=13, kpol=20,
                            level=False, witness=True)
    st['sec'] = time.time() - t0
    st['start'] = D[0]
    if chain is None:
        return dict(p=p, q=q, status='unsolved', **st)
    steps = [{'D': enc(*Dg), 'PD': pd_of(*Dg), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for Dg, mv in chain]
    cert = dict(format=FORMAT, components=1, start={'braid': word(p, q)},
                end='unknot' if end == 'unknot' else {'known': end},
                description=f'torus knot T({p},{q}) to {end}', steps=steps)
    R = st.pop('R')
    cert['start_R'] = R[0]
    for stp, w in zip(steps, R[1:]):
        if w is not None:
            stp['R'] = w
    msgs = []
    ok, methods = check(cert, log=msgs.append, tries=opts['tries'], record=True)
    weak = [s for s, h in methods if not h.startswith(('Reidemeister', 'Regina'))]
    return dict(p=p, q=q, status='solved' if ok else 'check_failed', end=end, moves=len(chain), weak=weak,
                cert=cert, msgs=msgs if not ok else [], **st)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--max-crossings', type=int, default=40)
    ap.add_argument('--minp', type=int, default=4)
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    ap.add_argument('--width', type=int, default=24)
    ap.add_argument('--budget', type=float, default=300)
    ap.add_argument('--tries', type=int, default=200)
    ap.add_argument('--pass', dest='passname', default='t1')
    ap.add_argument('--seed', type=int, default=1000)
    ap.add_argument('--out', default='results/torus')
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    logp = os.path.join(a.out, 'log.tsv')
    done = set()
    if os.path.exists(logp):
        for line in open(logp):
            f = line.rstrip('\n').split('\t')
            if len(f) > 3 and (f[2] == a.passname or f[3] == 'solved'):
                done.add((int(f[0]), int(f[1])))
    todo = sorted(((p, q) for p in range(a.minp, a.max_crossings) for q in range(p + 1, a.max_crossings + 1)
                   if math.gcd(p, q) == 1 and (p - 1) * q <= a.max_crossings and (p, q) not in done),
                  key=lambda t: ((t[0] - 1) * t[1], t))
    print(f'{len(todo)} torus knots to do, pass {a.passname}: {todo}', flush=True)
    opts = dict(width=a.width, budget=a.budget, tries=a.tries)
    with Pool(a.workers) as pool:
        for r in pool.imap_unordered(work, [(p, q, opts, a.seed + k) for k, (p, q) in enumerate(todo)]):
            if 'cert' in r:
                save(r['cert'], os.path.join(a.out, f"T_{r['p']}_{r['q']}.json"))
            with open(logp, 'a') as f:
                f.write('\t'.join(map(str, [r['p'], r['q'], a.passname, r['status'], r.get('end', ''),
                                            r.get('moves', ''), r['start'], r['depth'], r['seen'], f"{r['sec']:.1f}",
                                            ','.join(map(str, r.get('weak', [])))])) + '\n')
            print(f"T({r['p']},{r['q']}): {r['status']} {r.get('end', '')} {r.get('moves', '')} moves "
                  f"({r['start']} crossings, {r['sec']:.0f}s)", flush=True)
            if r['status'] == 'check_failed':
                print('CHECK FAILED', r['msgs'][-3:], flush=True)


if __name__ == '__main__':
    main()
