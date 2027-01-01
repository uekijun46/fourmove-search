"""Continuous realisation of recorded moves on a planar geometry.

Every elementary move (R1, R2, R3, arc pick-up) is realised as: lift an arc
above (or below) the whole diagram, slide it to a new route, lower it.  The new
route crosses exactly the edges prescribed by the recorded 'after' diagram;
it is found by least-cost paths on a raster of the plane, face by face.
"""
import math
import numpy as np
from scipy import ndimage
from skimage.draw import line as rline
from skimage.graph import MCP_Geometric
from geom import extract, zprofile, resample, cumlen, code
from record import isomorphism


# ---------------------------------------------------------------- helpers
def cyc_between(s, a, b, total):
    """is s strictly inside the cyclic interval (a -> b)?"""
    return 0 < (s - a) % total < (b - a) % total


def sub_polyline(P, S, total, a, b):
    """points of the closed polyline strictly inside the cyclic interval (a -> b),
    with exact endpoints at arclength a and b."""
    N = len(P)
    Pc = np.vstack([P, P[:1]])
    def at(s):
        s = s % total
        i = min(np.searchsorted(S, s, side='right') - 1, N - 1)
        t = (s - S[i]) / max(S[i + 1] - S[i], 1e-15)
        return Pc[i] * (1 - t) + Pc[i + 1] * t
    pts = [at(a)]
    idx = [i for i in range(N) if cyc_between(S[i], a, b, total)]
    idx.sort(key=lambda i: (S[i] - a) % total)
    pts += [P[i] for i in idx]
    pts.append(at(b))
    return np.array(pts), idx


def resample_open(Q, m):
    d = np.linalg.norm(np.diff(Q, axis=0), axis=1)
    s = np.concatenate([[0], np.cumsum(d)])
    t = np.linspace(0, s[-1], m)
    return np.stack([np.interp(t, s, Q[:, 0]), np.interp(t, s, Q[:, 1])], 1)


def chaikin(Q, it=2):
    for _ in range(it):
        R = [Q[0]]
        for a, b in zip(Q[:-1], Q[1:]):
            R.append(0.75 * a + 0.25 * b); R.append(0.25 * a + 0.75 * b)
        R.append(Q[-1])
        Q = np.array(R)
    return Q


# ---------------------------------------------------------------- diagram walking
def walk(adj, start_dart, stop):
    """walk along the knot leaving through start_dart; yield (crossing, pass type)
    until stop(c, type) is true (inclusive)."""
    c, i = start_dart
    out = []
    for _ in range(10000):
        d, j = adj[(c, i)]
        kind = 'under' if j % 2 == 0 else 'over'
        out.append((d, kind))
        if stop(d, kind):
            return out
        c, i = d, (j + 2) % 4
    raise RuntimeError('walk did not stop')


def pass_darts(kind):
    return (0, 2) if kind == 'under' else (1, 3)


# ---------------------------------------------------------------- raster routing
class Raster:
    def __init__(self, P, spacing, margin=0.25, div=2.0, dil=1):
        lo, hi = P.min(0), P.max(0)
        span = (hi - lo).max()
        self.lo = lo - margin * span
        self.h = spacing / div
        self.dil = dil
        self.shape = tuple(np.ceil((hi - lo + 2 * margin * span) / self.h).astype(int) + 1)

    def cell(self, p):
        q = np.round((np.asarray(p) - self.lo) / self.h).astype(int)
        return int(np.clip(q[0], 0, self.shape[0] - 1)), int(np.clip(q[1], 0, self.shape[1] - 1))

    def point(self, c):
        return self.lo + np.array(c, float) * self.h

    def obstacles(self, polylines):
        O = np.zeros(self.shape, bool)
        for Q in polylines:
            for a, b in zip(Q[:-1], Q[1:]):
                ca, cb = self.cell(a), self.cell(b)
                rr, cc = rline(ca[0], ca[1], cb[0], cb[1])
                O[rr, cc] = True
        return ndimage.binary_dilation(O, iterations=self.dil) if self.dil else O


def least_path(free, start, end, dist):
    cost = np.where(free, 1.0 + 6.0 / (dist + 0.7), np.inf)
    m = MCP_Geometric(cost)
    cum, _ = m.find_costs([start], [end])
    if not np.isfinite(cum[end]):
        return None
    return m.traceback(end)


def disk(shape, c, r):
    x0, y0 = c
    xs = slice(max(0, x0 - r), min(shape[0], x0 + r + 1))
    ys = slice(max(0, y0 - r), min(shape[1], y0 + r + 1))
    X, Y = np.ogrid[xs, ys]
    m = (X - x0) ** 2 + (Y - y0) ** 2 <= r * r
    return xs, ys, m


def route_through(raster, rest_lines, a_pt, a_dir, gates, b_pt, b_dir, gate_r=3):
    """least-cost route from a_pt to b_pt crossing the rest only at the given gates, in order."""
    O = raster.obstacles(rest_lines)
    cells = []
    cur = raster.cell(np.asarray(a_pt) + a_dir * 3 * raster.h)
    k = 0
    while O[cur] and k < 10:
        k += 1; cur = raster.cell(np.asarray(a_pt) + a_dir * (3 + k) * raster.h)
    targets = [g for g in gates] + [None]
    for g in targets:
        free = ~O.copy()
        if g is not None:
            gc = raster.cell(g)
            xs, ys, m = disk(free.shape, gc, gate_r)
            sub = free[xs, ys]; sub[m] = True; free[xs, ys] = sub
            end = gc
        else:
            end = raster.cell(np.asarray(b_pt) - b_dir * 3 * raster.h)
            k = 0
            while O[end] and k < 10:
                k += 1; end = raster.cell(np.asarray(b_pt) - b_dir * (3 + k) * raster.h)
        free[cur] = True; free[end] = True
        dist = ndimage.distance_transform_edt(free)
        p = least_path(free, cur, end, dist)
        if p is None:
            return None
        cells += p
        if g is not None:
            # continue from the far side of the gate
            back = np.array(p[max(0, len(p) - 6)], float)
            d = np.array(end, float) - back
            if np.linalg.norm(d) < 1e-9:
                return None
            d /= np.linalg.norm(d)
            nxt = tuple(np.round(np.array(end) + d * (gate_r + 2)).astype(int))
            if O[nxt]:
                nxt = tuple(np.round(np.array(end) + d * (gate_r + 4)).astype(int))
            cells.append(nxt)
            cur = nxt
    pts = np.array([raster.point(c) for c in cells])
    # thin the staircase and smooth
    keep = [0]
    for i in range(1, len(pts) - 1):
        if np.linalg.norm(pts[i] - pts[keep[-1]]) >= 2 * raster.h:
            keep.append(i)
    keep.append(len(pts) - 1)
    pts = pts[keep]
    Q = np.vstack([a_pt, pts, b_pt])
    return chaikin(Q, 2)


# ---------------------------------------------------------------- the generic reroute
def plan_reroute(P, z, ex, Bsnap, Asnap, kind, hl, spacing):
    """compute the arc to move and its new route. returns dict or raises."""
    total = ex['total']
    S, L = cumlen(P)
    nB, adjB, labB = Bsnap
    nA, adjA, labA = Asnap
    g = isomorphism((nB, adjB), (ex['n'], ex['adj']))
    assert g is not None, 'geometry does not match the before-diagram'
    lab2G = {labB[c]: g((c, 0))[0] for c in range(nB)}
    G2lab = {v: k for k, v in lab2G.items()}
    passes = ex['passes']
    m = len(passes)
    pidx = {(p[1], p[2]): k for k, p in enumerate(passes)}
    X = list(hl)
    # ---- arc passes (indices into passes)
    if kind.startswith('PU'):
        typ = 'over' if kind == 'PU-over' else 'under'
        arc = [pidx[(lab2G[l], typ)] for l in X]
    elif kind == 'R2':
        typ = 'over'
        arc = [pidx[(lab2G[l], 'over')] for l in X]
    elif kind == 'R3':
        arc = None
        for typ in ('over', 'under'):
            ks = sorted(pidx[(lab2G[l], typ)] for l in X)
            for a_, b_ in ((ks[0], ks[1]), (ks[1], ks[2]), (ks[2], ks[0])):
                if (b_ - a_) % m == 1:
                    arc = [a_, b_]; break
            if arc:
                break
        assert arc, 'no top/bottom strand in R3 triangle'
    elif kind == 'R1':
        c = lab2G[X[0]]
        ko, ku = pidx[(c, 'over')], pidx[(c, 'under')]
        typ = 'over'
        arc = [ko]
    else:
        raise ValueError(kind)
    arc = sorted(arc, key=lambda k: (k - arc[0]) % m)
    # make the arc a contiguous run
    first = min(arc, key=lambda k: min(((k - a) % m) for a in arc) if False else 0)
    run = None
    for st in arc:
        ks = [(st + t) % m for t in range(len(arc))]
        if set(ks) == set(arc):
            run = ks; break
    assert run is not None, 'arc passes are not contiguous'
    kprev, knext = (run[0] - 1) % m, (run[-1] + 1) % m
    sprev, snext = passes[kprev][0], passes[knext][0]
    sfirst, slast = passes[run[0]][0], passes[run[-1]][0]
    if kind == 'R1':
        # the arc contains the loop: from between the two passes of c to after the over pass
        if (ku - ko) % m == m - 1:     # under, then over
            sa = sfirst - ((sfirst - passes[ku][0]) % total) / 2
            sb = slast + ((snext - slast) % total) / 2
        else:                           # over, then under
            sa = sfirst - ((sfirst - sprev) % total) / 2
            sb = slast + ((passes[ku][0] - slast) % total) / 2
    else:
        # pick the endpoints with the most room around them
        from scipy.spatial import cKDTree
        tree = cKDTree(P)
        def roomy(s0, s1):
            best, bs = -1, None
            for f in (0.5, 0.4, 0.6, 0.3, 0.7, 0.25, 0.75):
                sc = (s0 + ((s1 - s0) % total) * f) % total
                i = min(np.searchsorted(S, sc, side='right') - 1, len(P) - 1)
                dd, jj = tree.query(P[i], k=min(40, len(P)))
                sep = np.minimum(np.abs(jj - i), len(P) - np.abs(jj - i))
                far = dd[sep > 6]
                room = far.min() if len(far) else 1.0
                if room > best * 1.15:
                    best, bs = room, sc
            return bs
        sa = roomy(sprev, sfirst)
        sb = roomy(slast, snext)
    sa %= total; sb %= total
    arc_G = {passes[k][1] for k in run}
    # R: crossings with both passes outside the arc (as labels)
    R_lab = {G2lab[c] for c in range(ex['n']) if c not in arc_G}
    # ---- the new arc in the after-diagram
    lprev = (G2lab[passes[kprev][1]], passes[kprev][2])
    lnext = (G2lab[passes[knext][1]], passes[knext][2])
    if kind == 'R1':
        cl = X[0]
        if (ku - ko) % m == m - 1:
            lprev = None   # arc starts inside the loop
    Ai = {labA[c]: c for c in range(nA)}
    def is_R(c):
        return labA[c] in R_lab
    newarc = None
    if lprev is not None and lnext is not None and lprev[0] in Ai and lnext[0] in Ai:
        cp = Ai[lprev[0]]
        for sl in pass_darts(lprev[1]):
            seq = walk(adjA, (cp, sl), lambda d, k: (labA[d], k) == lnext or (is_R(d) and (labA[d], k) != lnext))
            if seq[-1][0] == Ai[lnext[0]] and seq[-1][1] == lnext[1] and all(not is_R(d) for d, k in seq[:-1]):
                newarc = seq[:-1]; break
    if newarc is None:
        # arcs whose new route crosses nothing (R1/R2) or whose endpoint disappeared
        newarc = []
        if kind not in ('R1', 'R2'):
            raise RuntimeError('could not locate the new arc in the after-diagram')
    # ---- gates: for each new-arc pass, the rest edge it lies on
    gates = []
    edge_members = {}
    for (c, k) in newarc:
        other = 'under' if k == 'over' else 'over'
        ends = []
        for sl in pass_darts(other):
            seq = walk(adjA, (c, sl), lambda d, kk: is_R(d))
            ends.append(seq)
        e1 = (labA[ends[0][-1][0]], ends[0][-1][1])
        e2 = (labA[ends[1][-1][0]], ends[1][-1][1])
        # members on this edge in order from e2 to e1: reverse(ends[1]) , c , ends[0]
        order = [x for x in reversed(ends[1][:-1])] + [(c, other)] + ends[0][:-1]
        key = (e2, e1)
        gates.append((key, order.index((c, other)), len(order), labA[c]))
    gate_pts = []
    for key, pos, cnt, lab in gates:
        (l2, k2), (l1, k1) = key
        s2 = passes[pidx[(lab2G[l2], k2)]][0]
        s1 = passes[pidx[(lab2G[l1], k1)]][0]
        Rs = [p[0] for p in passes if G2lab[p[1]] in R_lab]
        # choose the cyclic direction from s2 to s1 without R passes in between and avoiding the arc
        cand = []
        for (u, v, rev) in ((s2, s1, False), (s1, s2, True)):
            inside = [s for s in Rs if cyc_between(s, u, v, total)]
            hits_arc = cyc_between((sa + 1e-9) % total, u, v, total)
            if not inside and not hits_arc:
                cand.append((u, v, rev))
        assert cand, 'rest edge not found in geometry'
        u, v, rev = cand[0]
        Q, _ = sub_polyline(P, S, total, u, v)
        frac = (pos + 1) / (cnt + 1)
        if rev:
            frac = 1 - frac
        d = np.linalg.norm(np.diff(Q, axis=0), axis=1); cs = np.concatenate([[0], np.cumsum(d)])
        t = frac * cs[-1]
        gate_pts.append(np.array([np.interp(t, cs, Q[:, 0]), np.interp(t, cs, Q[:, 1])]))
    # order gates along the new arc (newarc order)
    old_arc, arc_idx = sub_polyline(P, S, total, sa, sb)
    rest, rest_idx = sub_polyline(P, S, total, sb, sa)
    return dict(sa=sa, sb=sb, typ=typ, old_arc=old_arc, arc_idx=arc_idx, rest=rest, rest_idx=rest_idx,
                gates=gate_pts, newarc=newarc)


def realise(P, z, ex, plan, Asnap, spacing):
    """compute the new curve; returns (P_new, z_lift_new, route) or None."""
    rest = plan['rest']; old = plan['old_arc']
    a_pt, b_pt = old[0], old[-1]
    a_dir = old[1] - old[0]; a_dir /= np.linalg.norm(a_dir)
    b_dir = old[-1] - old[-2]; b_dir /= np.linalg.norm(b_dir)
    route = None
    for div, dil, gr in ((2.0, 1, 3), (3.0, 1, 4), (4.0, 1, 5), (4.0, 0, 3), (6.0, 1, 6)):
        raster = Raster(P, spacing, div=div, dil=dil)
        route = route_through(raster, [rest], a_pt, a_dir, plan['gates'], b_pt, b_dir, gate_r=gr)
        if route is not None:
            break
    if route is None:
        return None
    route = resample_open(route, max(8, int(np.sum(np.linalg.norm(np.diff(route, axis=0), axis=1)) / spacing)))
    newP = np.vstack([route[:-1], rest[:-1]])
    return newP, route


def lifted_heights(n_route, n_rest, z_rest, typ, H=2.6):
    s = np.linspace(0, 1, n_route)
    ramp = np.clip(np.minimum(s, 1 - s) / 0.08, 0, 1)
    ramp = ramp * ramp * (3 - 2 * ramp)
    zr = (H + 0.6 * s) * ramp
    if typ == 'under':
        zr = -zr
    return zr


def rest_heights(plan, z):
    """heights of the rest polyline (exact, by index)."""
    zi = z[plan['rest_idx']]
    return np.concatenate([[zi[0] if len(zi) else 0.0], zi, [zi[-1] if len(zi) else 0.0]])


def arc_heights(plan, z):
    zi = z[plan['arc_idx']]
    return np.concatenate([[zi[0] if len(zi) else 0.0], zi, [zi[-1] if len(zi) else 0.0]])
