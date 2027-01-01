"""Beam search v3: stronger dedupe key, plateau escape by raising noise.
usage: python beam3.py START_PKL_OR_NAME WIDTH DEPTH SEED
"""
import sys, random, time, pickle, re
from fm import *
from cables import *
from alex import alex_abs

def key(n, adj):
    fs = tuple(sorted(len(f) for f in faces(n, adj)))
    a = round(alex_abs(n, adj, 1j) or -1, 3); b = round(alex_abs(n, adj, complex(-0.5, 0.8660254)) or -1, 3)
    return (n, fs, a, b)

def run(start, width, depth, seed, maxn, log):
    global start_d, seed_g, src_name
    start_d, seed_g = start, seed
    rng = random.Random(seed)
    n, adj = simplify(*start, mode='global')
    beam = [(n, adj, [])]; seen = {key(n, adj)}; best = n; stall = 0; noise = 2.0
    for d in range(depth):
        cand = []
        for (n, adj, path) in beam:
            for mv, (m, a) in all_moves(n, adj):
                k, b = simplify(m, a, mode='basic')
                if k > maxn: continue
                kk = key(k, b)
                if kk in seen: continue
                seen.add(kk)
                cand.append((k + rng.random() * noise, k, b, path + [((n, adj), mv)]))
        if not cand: break
        cand.sort(key=lambda x: x[0])
        pool = cand[:width * 3] + rng.sample(cand[width * 3:], min(width, max(0, len(cand) - width * 3)))
        nb = []
        for _, k, b, p in pool:
            k2, b2 = simplify(k, b, mode='global')
            if k2 == 0 or (k2 <= 8 and is_unknot(k2, b2)):
                log(f"FOUND at depth {d+1}"); return p
            nb.append((k2 + rng.random() * noise, k2, b2, p))
        nb.sort(key=lambda x: x[0])
        beam = [(k, b, p) for _, k, b, p in nb[:width]]
        for (k, b, p) in beam:
            try:
                ids = [str(x) for x in diag_to_link(k, b).exterior().identify()]
            except Exception:
                ids = []
            small = [x for x in ids if re.match(r'^(K(\d+)[an]\d+|(\d+)_\d+)\(0,0\)$', x)]
            cn = []
            for x in small:
                m = re.match(r'^K(\d+)', x) or re.match(r'^(\d+)_', x)
                cn.append(int(m.group(1)))
            if cn and min(cn) <= 12:
                log(f"TARGET: reached known knot {small} ({k} crossings in diagram)")
                pickle.dump((src_name, start_d, p, (k, b)), open(f"target3_{seed_g}.pkl", "wb"))
                return p
        if beam[0][0] < best: best = beam[0][0]; stall = 0; noise = 2.0
        else:
            stall += 1
            if stall % 5 == 0: noise *= 1.6
        log(f"depth {d+1}: beam {[x[0] for x in beam[:8]]} best {best} noise {noise:.1f} seen {len(seen)}")
    return None

src_name = None
if __name__ == '__main__':
    src, width, depth, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    start = pickle.load(open(src, 'rb')) if src.endswith('.pkl') else from_braid(eval(src))
    src_name = src
    t0 = time.time()
    def log(s): print(f"[{time.time()-t0:7.0f}s] {s}", flush=True)
    log(f"start {src}: {start[0]} crossings")
    p = run(start, width, depth, seed, start[0] + 12, log)
    if p:
        pickle.dump((src, start, p), open(f"path3_{seed}.pkl", "wb")); log("saved")
    else: log("no path found")
