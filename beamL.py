"""Beam search for a 4-move unknotting sequence.
usage: python beam.py NAME WIDTH DEPTH SEED
"""
import sys, random, time, pickle
from fm import *
from cables import *


def key(n, adj):
    fs = sorted(len(f) for f in faces(n, adj))
    return (n, tuple(fs))


def run(start, width, depth, seed, maxn, log):
    rng = random.Random(seed)
    n, adj = simplify(*start, mode='global')
    beam = [(n, adj, [])]
    seen = {key(n, adj)}
    best = n
    for d in range(depth):
        cand = []
        for (n, adj, path) in beam:
            for mv, (m, a) in all_moves(n, adj):
                k, b = simplify(m, a, mode='basic')
                if k > maxn:
                    continue
                kk = key(k, b)
                if kk in seen:
                    continue
                seen.add(kk)
                cand.append((k + rng.random() * 3.0, k, b, path + [((n, adj), mv)]))
        if not cand:
            break
        cand.sort(key=lambda x: x[0])
        nb = []
        for _, k, b, p in cand[:width * 4]:
            k2, b2 = simplify(k, b, mode='global')
            if k2 == 0 or (k2 == 2 and abs(diag_to_link(k2, b2).linking_matrix()[0][1]) == 1):
                log(f"FOUND at depth {d+1}: path length {len(p)}")
                return p, (k2, b2)
            nb.append((k2 + rng.random() * 2.0, k2, b2, p))
        nb.sort(key=lambda x: x[0])
        beam = [(k, b, p) for _, k, b, p in nb[:width]]
        best = min(best, beam[0][0])
        log(f"depth {d+1}: beam crossings {[x[0] for x in beam[:8]]} best-ever {best} seen {len(seen)}")
    return None, None


if __name__ == '__main__':
    name, width, depth, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    words = {'tref+1': cable(TREF, 1), 'tref-1': cable(TREF, -1),
             'fig8': cable(FIG8, 1), 'Ptref': double(TREF), 'Pfig8': double(FIG8), 'c52+1': cable([1,1,1,2,-1,2], 1), 'c52-1': cable([1,1,1,2,-1,2], -1), '4_1': None, '9_40': None}
    if name == 'fig8alt':
        start = pickle.load(open('fig8cable_alt.pkl', 'rb'))
    elif words.get(name) is None:
        start = link_to_diag(spherogram.Link(name))
    else:
        start = from_braid(words[name])
    maxn = start[0] + 10
    t0 = time.time()
    def log(s):
        print(f"[{time.time()-t0:7.0f}s] {s}", flush=True)
    log(f"start {name}: {start[0]} crossings, width {width}, maxn {maxn}")
    path, end = run(start, width, depth, seed, maxn, log)
    if path:
        pickle.dump((name, start, path), open(f"pathL_{name}_{seed}.pkl", "wb"))
        log(f"saved path {path}")
    else:
        log("no path found")
