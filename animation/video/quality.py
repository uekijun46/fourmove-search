"""Visual quality of a diagram geometry, in units of the sample spacing sp.

ang  : smallest crossing angle (degrees, in [0, 90])
dx   : smallest distance from a crossing point to a strand that does not pass through it
dss  : smallest distance between two strands, ignoring the pairs that meet at a common crossing
"""
import math
import numpy as np
from scipy.spatial import cKDTree
from geom import extract, cumlen


def densify(P, step):
    S, L = cumlen(P)
    tot = S[-1]
    m = max(12, int(math.ceil(tot / step)))
    t = np.linspace(0, tot, m, endpoint=False)
    Pc = np.vstack([P, P[:1]])
    Q = np.stack([np.interp(t, S, Pc[:, 0]), np.interp(t, S, Pc[:, 1])], 1)
    return Q, t, tot


def cyc(a, b, tot):
    d = np.abs(a - b) % tot
    return np.minimum(d, tot - d)


def quality(P, z, sp, ex=None, win=4.0, rad=3.0, near=None, near_r=5.0):
    if ex is None:
        ex = extract(P, z)
    Q, sq, tot = densify(P, sp / 3)
    passes = ex['passes']
    res = dict(n=ex['n'], ang=90.0, dx=rad, dss=rad, where_dx=None, where_dss=None, where_ang=None)
    D = np.roll(P, -1, axis=0) - P
    X, Sx, Tg = {}, {}, {}
    for s, c, kind, i, t in passes:
        X[c] = P[i] + t * D[i]
        Sx.setdefault(c, []).append(s)
        Tg[(c, kind)] = D[i] / max(np.linalg.norm(D[i]), 1e-15)
    if near is not None and len(near):
        ntree = cKDTree(near)
        def isnear(p):
            return ntree.query(p)[0] <= near_r * sp
    else:
        def isnear(p):
            return True
    for c in X:
        if not isnear(X[c]):
            continue
        a = abs(float(Tg[(c, 'over')] @ Tg[(c, 'under')]))
        ang = math.degrees(math.acos(min(1.0, a)))
        if ang < res['ang']:
            res['ang'] = ang; res['where_ang'] = X[c]
    tree = cKDTree(Q)
    W = win * sp
    for c, x in X.items():
        if not isnear(x):
            continue
        idx = np.array(tree.query_ball_point(x, rad * sp), int)
        if len(idx) == 0:
            continue
        far = np.ones(len(idx), bool)
        for s in Sx[c]:
            far &= cyc(sq[idx], s, tot) > W
        if far.any():
            d = np.linalg.norm(Q[idx[far]] - x, axis=1).min() / sp
            if d < res['dx']:
                res['dx'] = float(d); res['where_dx'] = x
    # nearest pass (crossing id, arclength distance) of each dense point
    if passes:
        ps = np.array([p[0] for p in passes]); pc = np.array([p[1] for p in passes])
        order = np.argsort(ps); ps = ps[order]; pc = pc[order]
        k = np.searchsorted(ps, sq) % len(ps)
        km = (k - 1) % len(ps)
        d1 = cyc(sq, ps[k], tot); d2 = cyc(sq, ps[km], tot)
        nc = np.where(d1 < d2, pc[k], pc[km]); nd = np.minimum(d1, d2)
    else:
        nc = -np.ones(len(Q), int); nd = np.full(len(Q), np.inf)
    pr = tree.query_pairs(rad * sp, output_type='ndarray')
    if len(pr):
        i, j = pr[:, 0], pr[:, 1]
        ok = cyc(sq[i], sq[j], tot) > W
        same = (nc[i] == nc[j]) & (nd[i] < W) & (nd[j] < W)
        ok &= ~same
        if near is not None and len(near):
            dn = ntree.query(Q)[0] <= near_r * sp
            ok &= dn[i] | dn[j]
        if ok.any():
            dd = np.linalg.norm(Q[i[ok]] - Q[j[ok]], axis=1)
            a = int(np.argmin(dd))
            if dd[a] / sp < res['dss']:
                res['dss'] = float(dd[a] / sp); res['where_dss'] = (Q[i[ok]][a] + Q[j[ok]][a]) / 2
    # distance between crossings
    res['dcc'] = rad + 1.0; res['where_dcc'] = None
    cs = [c for c in X if isnear(X[c])]
    if len(X) > 1 and cs:
        XX = np.array([X[c] for c in X]); xt = cKDTree(XX)
        for c in cs:
            dd, jj = xt.query(X[c], k=2)
            if dd[1] / sp < res['dcc']:
                res['dcc'] = float(dd[1] / sp); res['where_dcc'] = (X[c] + XX[jj[1]]) / 2
    res['score'] = min(res['dx'] / 2.0, res['dss'] / 1.5, res['ang'] / 35.0, res['dcc'] / 3.0)
    return res


def fmt(q):
    return f"ang {q['ang']:.0f} dx {q['dx']:.2f} dss {q['dss']:.2f} dcc {q.get('dcc', 9):.2f} score {q['score']:.2f}"
