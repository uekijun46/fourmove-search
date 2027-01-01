"""Knot-level beam search for 4-move trivialization.
States are deduplicated by knot invariants (|Delta| at several roots of unity),
so the beam holds distinct knots.  Each knot keeps its smallest diagram found.
usage: python kbeam.py START.pkl WIDTH DEPTH SEED [TAG]
"""
import sys, random, time, pickle, re, cmath
from multiprocessing import Pool
from fm import *
from alex import alex_abs

ROOTS = [cmath.exp(2j * cmath.pi * k / m) for (k, m) in
         [(1, 4), (1, 3), (1, 5), (2, 5), (1, 6), (1, 7), (2, 7), (1, 8), (3, 8)]]
KNOWN = re.compile(r'^(K(\d+)[an]\d+|(\d+)_\d+)\(0,0\)$')


def kkey(n, adj):
    v = []
    for z in ROOTS:
        a = alex_abs(n, adj, z)
        if a is None:
            return None
        v.append(round(a, 4))
    return tuple(v)


def child(args):
    n, adj, mv = args
    r = insert_twist(n, adj, mv[0], mv[1], mv[2], 4)
    if r is None:
        return None
    k, b = simplify(*r, mode='basic')
    k, b = simplify(k, b, mode='level')
    return (k, b, kkey(k, b), mv)


def polish(args):
    k, b = args
    k2, b2 = simplify(k, b, mode='global')
    return k2, b2


def small_known(k, b):
    if k == 0:
        return ['unknot']
    try:
        ids = [str(x) for x in diag_to_link(k, b).exterior().identify()]
    except Exception:
        return []
    out = []
    for x in ids:
        m = KNOWN.match(x)
        if m:
            c = int(m.group(2) or m.group(3))
            if c <= 12:
                out.append(x)
    return out


def moves_of(n, adj):
    res = []
    for f in faces(n, adj):
        for a in range(len(f)):
            for b in range(a + 1, len(f)):
                for s in (1, -1):
                    res.append((f[a], f[b], s))
    return res


def main():
    src, width, depth, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    tag = sys.argv[5] if len(sys.argv) > 5 else src.replace('.pkl', '')
    rng = random.Random(seed)
    start = pickle.load(open(src, 'rb'))
    t0 = time.time()
    def log(s):
        print(f"[{time.time()-t0:7.0f}s] {s}", flush=True)
    pool = Pool(2)
    n, adj = simplify(*start, mode='global')
    k0 = kkey(n, adj)
    best_diag = {k0: (n, adj)}
    parent = {k0: None}            # knot key -> (parent key, parent diagram, move)
    beam = [k0]
    seen = {k0}
    maxn = n + 14
    log(f"start {tag}: {n} crossings")
    for d in range(depth):
        jobs = []
        for key in beam:
            bn, badj = best_diag[key]
            for mv in moves_of(bn, badj):
                jobs.append((bn, badj, mv))
        rng.shuffle(jobs)
        results = pool.map(child, jobs, chunksize=64)
        newk = {}
        for job, res in zip(jobs, results):
            if res is None or res[2] is None:
                continue
            k, b, key, mv = res
            if k > maxn:
                continue
            if key in seen:
                if key in best_diag and k < best_diag[key][0]:
                    best_diag[key] = (k, b)
                continue
            src_key = kkey(job[0], job[1])
            if key not in newk or k < newk[key][0]:
                newk[key] = (k, b, src_key, (job[0], job[1]), mv)
        if not newk:
            log("frontier empty"); break
        # rank candidates; polish the best ones with global simplification
        cand = sorted(newk.items(), key=lambda kv: kv[1][0] + rng.random() * 2.5)
        top = cand[:width * 3]
        pol = pool.map(polish, [(v[0], v[1]) for _, v in top])
        scored = []
        for (key, v), (k2, b2) in zip(top, pol):
            seen.add(key)
            best_diag[key] = (k2, b2)
            parent[key] = (v[2], v[3], v[4])
            scored.append((k2 + rng.random() * 2.5, key))
        for key, v in cand[width * 3:]:
            seen.add(key)
        scored.sort()
        beam = [key for _, key in scored[:width]]
        # target check
        for key in beam[:width]:
            k2, b2 = best_diag[key]
            hit = small_known(k2, b2) if k2 <= 20 else []
            if hit:
                log(f"TARGET {hit} with {k2}-crossing diagram at depth {d+1}")
                chain = []
                cur = key
                while parent.get(cur):
                    pk, pdiag, mv = parent[cur]
                    chain.append((pdiag, mv))
                    cur = pk
                chain.reverse()
                pickle.dump((tag, start, chain, (k2, b2), hit), open(f"ktarget_{tag}_{seed}.pkl", "wb"))
                log(f"saved chain of {len(chain)} moves")
                return
        cs = [best_diag[k][0] for k in beam[:10]]
        log(f"depth {d+1}: beam {cs} distinct knots seen {len(seen)}")
    log("no target")


if __name__ == '__main__':
    main()
