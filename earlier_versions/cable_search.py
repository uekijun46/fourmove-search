"""4-move search for the (2,1)- and (2,-1)-cables of the knots of at most 10 crossings (Rolfsen's table).

usage: python3 cable_search.py [--max-crossings 10] [--only 3_1,5_2] [--q 1,-1] [--workers W] [--width 12]
                               [--depth 10000] [--budget 600] [--extra 12] [--tries 200] [--pass NAME] [--seed 1000]
                               [--out results/cables] [--kpol 20] [--level 0] [--noise 2.5]

Every knot K of the table with both q = 1 and q = -1 (the mirror image of C_{2,1}(K) is C_{2,-1}(mirror K), so this
covers the (2,1)-cables of all knots of at most 10 crossings and of their mirror images).  The certificate starts at
C_{2,q}(K) = cablelib.cable_diagram(K, q).  Its first moves are the 4-moves between the two parallel strands that
take C_{2,q}(K) to C_{2,q'}(K), where q' = 2w +- 1 = q mod 4 (w the writhe of the table diagram of K), whose diagram
has 4c + 1 crossings; from there a knot-level beam search (table_search.search) looks for 4-moves to
  - the unknot or a prime knot of at most 12 crossings (Dabkowski-Jablan-Khan-Sahi), or
  - a prime knot of 13 crossings, whose certificate results/13/<name>.json exists (check.py checks it too).
Output: <out>/<K>_q<q>.json (fourmove-cert/2) and <out>/log.tsv; resumable like table_search.py.
"""
import argparse, os, re, sys, time, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
import spherogram
from fm import insert_twist, simplify, faces, diag_to_link, link_to_diag
from certlib import FORMAT, enc, pd_of, check, save, reidemeister_match
from cablelib import cable_diagram, writhe
from table_search import search, known_small, moves_of

HERE = os.path.dirname(os.path.abspath(__file__))
K13 = re.compile(r'^K13[an]\d+$')


def known13(n, adj):
    """known_small, extended by the 13-crossing knots that have a certificate in results/13/."""
    name = known_small(n, adj)
    if name or n == 0 or n > 26:
        return name
    try:
        ids = [x.name() for x in diag_to_link(n, adj).exterior().identify()]
    except Exception:
        return None
    for x in ids:
        if K13.match(x) and os.path.exists(os.path.join(HERE, 'results', '13', x + '.json')):
            return x
    return None


def table(maxc):
    out = []
    for c in range(3, maxc + 1):
        i = 1
        while True:
            try:
                spherogram.Link(f'{c}_{i}')
            except Exception:
                break
            out.append(f'{c}_{i}')
            i += 1
    return out


def prefix(K, q):
    """Steps taking C_{2,q}(K) to C_{2,q'}(K) with |q' - 2w| = 1, q' = q mod 4: list of (diagram, move), and q'."""
    n, adj = link_to_diag(spherogram.Link(K))
    w = writhe(n, adj)
    qq = 2 * w + 1 if (2 * w + 1 - q) % 4 == 0 else 2 * w - 1
    steps = []
    cur = q
    while cur != qq:
        nxt = cur + 4 if qq > cur else cur - 4
        D = cable_diagram(K, cur)
        T = cable_diagram(K, nxt)
        found = None
        for mv in moves_of(*D):
            r = insert_twist(*D, mv[0], mv[1], mv[2], 4)
            if r is None:
                continue
            if simplify(*r, mode='basic')[0] > T[0]:
                continue
            if reidemeister_match(r, T, tries=3) is not None:
                found = mv
                break
        if found is None:
            raise RuntimeError(f'no twist-removing 4-move found for {K}, q = {cur}')
        steps.append((D, found))
        cur = nxt
    return steps, qq


def certificate(K, q, chain, end, tries):
    steps = [{'D': enc(*D), 'PD': pd_of(*D), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for D, mv in chain]
    cert = dict(format=FORMAT, components=1, start={'cable': {'knot': K, 'q': q}},
                end='unknot' if end == 'unknot' else {'known': end},
                description=f'(2,{q})-cable of {K} to {end}', steps=steps)
    msgs = []
    ok, methods = check(cert, log=msgs.append, tries=tries, record=True)
    return cert, ok, methods, msgs


def work(args):
    K, q, opts, seed = args
    t0 = time.time()
    pre, qq = prefix(K, q)
    D = cable_diagram(K, qq)
    chain, end, st = search(D, opts['width'], opts['depth'], opts['budget'], opts['extra'], seed,
                            known=known13, kmax=13, kpol=opts['kpol'], level=opts['level'], noise=opts['noise'])
    st['sec'] = time.time() - t0
    st['start'] = D[0]
    st['twists'] = len(pre)
    if chain is None:
        return dict(K=K, q=q, status='unsolved', **st)
    cert, ok, methods, msgs = certificate(K, q, pre + chain, end, opts['tries'])
    weak = [s for s, h in methods if not h.startswith(('Reidemeister', 'Regina'))]
    return dict(K=K, q=q, status='solved' if ok else 'check_failed', end=end, moves=len(pre) + len(chain),
                weak=weak, cert=cert, msgs=msgs if not ok else [], **st)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--max-crossings', type=int, default=10)
    ap.add_argument('--only', default='')
    ap.add_argument('--q', default='1,-1')
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    ap.add_argument('--width', type=int, default=12)
    ap.add_argument('--depth', type=int, default=10000)
    ap.add_argument('--budget', type=float, default=600)
    ap.add_argument('--extra', type=int, default=12)
    ap.add_argument('--tries', type=int, default=200)
    ap.add_argument('--pass', dest='passname', default='c1')
    ap.add_argument('--seed', type=int, default=1000)
    ap.add_argument('--out', default='results/cables')
    ap.add_argument('--kpol', type=int, default=20, help='identify polished beam diagrams of at most KPOL crossings')
    ap.add_argument('--level', type=int, default=0, help='1: simplify children also by level mode (slower)')
    ap.add_argument('--noise', type=float, default=2.5)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    logp = os.path.join(a.out, 'log.tsv')
    done, solved = set(), set()
    if os.path.exists(logp):
        for line in open(logp):
            f = line.rstrip('\n').split('\t')
            if len(f) > 3:
                if f[2] == a.passname:
                    done.add(f[0] + ' ' + f[1])
                if f[3] == 'solved':
                    solved.add(f[0] + ' ' + f[1])
    knots = a.only.split(',') if a.only else table(a.max_crossings)
    qs = [int(x) for x in a.q.split(',')]
    todo = [(K, q) for K in knots for q in qs if f'{K} {q}' not in done and f'{K} {q}' not in solved]
    print(f'{len(todo)} cables to do, pass {a.passname}', flush=True)
    opts = dict(width=a.width, depth=a.depth, budget=a.budget, extra=a.extra, tries=a.tries, kpol=a.kpol,
                level=bool(a.level), noise=a.noise)
    t0 = time.time()
    cnt = {'solved': 0, 'unsolved': 0, 'check_failed': 0}
    with Pool(a.workers) as pool:
        for r in pool.imap_unordered(work, [(K, q, opts, a.seed + k) for k, (K, q) in enumerate(todo)]):
            cnt[r['status']] += 1
            if 'cert' in r:
                save(r['cert'], os.path.join(a.out, f"{r['K']}_q{r['q']:+d}.json"))
            with open(logp, 'a') as f:
                f.write('\t'.join(map(str, [r['K'], r['q'], a.passname, r['status'], r.get('end', ''),
                                            r.get('moves', ''), r['twists'], r['start'], r['depth'], r['seen'],
                                            f"{r['sec']:.1f}", ','.join(map(str, r.get('weak', [])))])) + '\n')
            tot = sum(cnt.values())
            el = time.time() - t0
            print(f"[{el:7.0f}s] {r['K']} q={r['q']:+d}: {r['status']} {r.get('end', '')} "
                  f"{r.get('moves', '')} moves ({r['sec']:.0f}s)  {tot}/{len(todo)} {cnt}", flush=True)
            if r['status'] == 'check_failed':
                print('CHECK FAILED', r['msgs'][-3:], flush=True)


if __name__ == '__main__':
    main()
