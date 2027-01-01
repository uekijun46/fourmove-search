"""round_ends.py UNI OUT: the corners at the ends of the arcs are rounded.

In the pictures of UNI (union.py: X_r, ..., X_0), an arc that was put back lies taut and meets the rest of the curve at a corner at
both of its ends.  Here the first piece of the arc at each end is laid again: it leaves the rest of the curve in the direction of
the rest and turns evenly into the arc.  Only points of the arc move, and the same points move in every picture that has this arc
at its old place, so the pictures still differ only in the arcs.  A rounding is taken only if every picture keeps its diagram and
its room."""
import sys, os, pickle, numpy as np
UNI, OUT = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0], '/tmp/tight/rev_tmp']
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
import anim_local as L
from anim_local import SP
from anim_tight import quality
import bclib as B, tight as TG, straight as W
from scipy.spatial import cKDTree
env = lambda k, d: float(os.environ.get(k, d))
u = pickle.load(open(UNI, 'rb')); g = u['g']; pics = [(np.asarray(P, float) / g, np.asarray(z, float)) for P, z in u['pics']]; codes = [TG.dg(*p)[1] for p in pics]
TMAX, WIN = env('RTURN', '30'), env('RWIN', '1.0')
def qual(p):
    d = quality(p[0] * g, p[1], SP * g); return np.array([d['dss'], d['dcc'], d['dx']])
FLOOR = np.array([env('RDSS', '1.3'), env('RDCC', '2.0'), env('RDX', '1.3')])
def walk(P, i, s, w):
    """index of the point at arclength w from point i in direction s (+1, -1)"""
    n = len(P); j = i; d = 0.0
    while d < w:
        k = (j + s) % n; d += np.linalg.norm(P[k] - P[j]); j = k
        if j == i: break
    return j
def turn(P, i, w=None):
    w = (w or WIN) * SP; a, b = walk(P, i, -1, w), walk(P, i, 1, w); v1, v2 = P[i] - P[a], P[b] - P[i]
    return float(np.degrees(np.arccos(np.clip(v1 @ v2 / max(1e-12, np.linalg.norm(v1) * np.linalg.norm(v2)), -1, 1))))
def off_run(E, Lt):
    """the longest run (first index, length) of points of E that do not lie on the picture Lt"""
    off = cKDTree(B.dense(Lt, 12)).query(E)[0] > 0.15 * SP; n = len(E)
    if off.all() or not off.any(): return None
    s0 = int(np.where(~off)[0][0]); best = (0, 0); i = 0
    while i < n:
        k = (s0 + i) % n
        if off[k]:
            m = 0
            while off[(k + m) % n]: m += 1
            if m > best[1]: best = (k, m)
            i += m
        else: i += 1
    return best
from geom import extract, cumlen
def smooth_at(E, zE, j0, side, sig, R, kind=None):
    """the picture with the corner at point j0 rounded: near j0 every point goes to the mean of the curve around it (Gaussian, width sig SP
    along the curve); the change fades out within R SP on the side of the arc and, on the side of the rest, before the next crossing.
    Returns the indices that move and their new places"""
    n = len(E); S, _ = cumlen(E); tot = S[-1]; s0 = S[j0]
    ps = np.array([p[0] for p in extract(E, zE)['passes'] if kind is None or p[2] != kind]); dr = (((s0 - ps) * side) % tot).min() if len(ps) else 9.0    # along the rest to its next crossing of the other kind (through a crossing of the kind of the arc, the arc that moves can be longer)
    Rr = min(R, dr / SP - 0.8); Ra = R; T = 1.0
    if Rr < 0.6: Rr = 0.6
    C = np.vstack([E, E[:1]]); f = lambda x: np.stack([np.interp(x % tot, S, C[:, 0]), np.interp(x % tot, S, C[:, 1])], -1)
    k = np.linspace(-3, 3, 61); wk = np.exp(-k * k / 2); wk /= wk.sum(); idx = []; new = []
    for d in range(-n // 2, n // 2):
        j = (j0 + d) % n; u = ((S[j] - s0 + tot / 2) % tot - tot / 2) * side / SP     # signed arclength in SP: positive on the arc
        lim = Ra if u > 0 else Rr
        if abs(u) >= lim: continue
        w = min(1.0, (lim - abs(u)) / T); w = w * w * (3 - 2 * w); g_ = (f(S[j] + k * sig * SP) * wk[:, None]).sum(0)
        idx.append(j); new.append((1 - w) * E[j] + w * g_)
    return np.array(idx), np.array(new), Rr
done = 0; tried = 0
for i in range(len(pics) - 1):
    run = off_run(pics[i + 1][0], pics[i][0])
    if run is None: print('X%d: the arc was not found' % (len(pics) - 2 - i)); continue
    a, m = run; name = 'X%d' % (len(pics) - 2 - i); n = len(pics[i + 1][0])
    ends = [((a - 1) % n, 1, 'A'), ((a + m) % n, -1, 'B')]; anchors = [pics[i + 1][0][j].copy() for j, _, _ in ends]
    S_, _ = cumlen(pics[i + 1][0]); lo_, hi_ = S_[a], S_[(a + m - 1) % n]; inarc = (lambda x: lo_ <= x <= hi_) if lo_ <= hi_ else (lambda x: x >= lo_ or x <= hi_)
    kinds = [p[2] for p in extract(*pics[i + 1])['passes'] if inarc(p[0])]; akind = max(set(kinds), key=kinds.count) if kinds else None      # the arc passes over or under
    for (j_, side, tag), anc in zip(ends, anchors):
        E, zE = pics[i + 1]; j0 = int(cKDTree(E).query(anc)[1])                   # the point of the rest at this end
        lo, hi = walk(E, j0, -1, 4 * SP), walk(E, j0, 1, 4 * SP); cand = [(lo + d) % n for d in range((hi - lo) % n + 1)]; tt = [turn(E, c) for c in cand]
        j0 = cand[int(np.argmax(tt))]; t0 = max(tt); anc = E[j0].copy()           # the sharpest point near this end
        if t0 <= TMAX: print('%s end %s: turn %.0f degrees, left' % (name, tag, t0)); continue
        tried += 1; ok = None
        for sig, R in ((1.6, 6.0), (1.3, 5.0), (1.0, 4.0), (0.8, 3.2), (0.6, 2.5), (0.45, 2.0)):
            idx, new, Rr = smooth_at(E, zE, j0, side, sig, R, akind); old = E[idx].copy(); plan = []; fail = None
            for mm in range(i + 1, len(pics)):                     # the same points in every earlier picture
                Pm, zm = pics[mm]; d_, k_ = cKDTree(Pm).query(old)
                if d_.max() > 1e-6: fail = 'X%d has these points at another place' % (len(pics) - 1 - mm); break
                Pn = Pm.copy(); Pn[k_] = new
                try: zn = W.height(Pn, (Pm, zm))
                except Exception as e: zn = None
                if zn is None or TG.dg(Pn, zn)[1] != codes[mm]: fail = 'X%d would be another diagram' % (len(pics) - 1 - mm); break
                q0, q1 = qual((Pm, zm)), qual((Pn, zn))
                if (q1 < np.minimum(q0, FLOOR) - 1e-6).any(): fail = 'X%d would lose room (%s -> %s)' % (len(pics) - 1 - mm, np.round(q0, 2), np.round(q1, 2)); break
                plan.append((mm, Pn, zn))
            if fail:
                if os.environ.get('RVERB'): print('   %s end %s, width %.2f SP: %s' % (name, tag, sig, fail))
                continue
            Pn = plan[0][1]; jn = int(cKDTree(Pn).query(anc)[1]); t1 = max(turn(Pn, (jn + d) % n) for d in range(-8, 9))
            if ok is None or t1 < ok[0]: ok = (t1, sig, plan, Rr)
            if t1 <= TMAX: break
        if ok is not None and ok[0] > t0 - 5: ok = None            # (no gain)
        if ok is None: print('%s end %s: turn %.0f degrees, no rounding possible' % (name, tag, t0)); continue
        for mm, Pn, zn in ok[2]: pics[mm] = (Pn, zn)
        done += 1; print('%s end %s: turn %.0f -> %.0f degrees (width %.2f SP, %.1f SP of the rest moved with it, in %d pictures)' % (name, tag, t0, ok[0], ok[1], ok[3], len(ok[2])))
assert all(TG.dg(*p)[1] == c for p, c in zip(pics, codes))
pickle.dump(dict(u, pics=[(P * g, z) for P, z in pics], rounded=done), open(OUT, 'wb'), protocol=5); print('rounded %d of %d corners; written %s' % (done, tried, OUT))
