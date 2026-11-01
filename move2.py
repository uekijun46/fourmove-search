"""Route planning with genericity constraints (v2).

Compared with move.py:
 * each gate (the place where the new arc crosses a rest edge) is put at the point of
   the edge with the most room (far from crossings and from other strands);
 * the route crosses each gate perpendicularly along a short straight segment;
 * the least-cost search penalises closeness to strands and, more strongly, to crossings;
 * the found route is relaxed as an elastic band inside its faces (gates fixed).
"""
import math
import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree
from skimage.draw import line as rline
from skimage.graph import MCP_Geometric
from geom import extract, zprofile, resample, cumlen, code
from record import isomorphism
from move import (cyc_between, sub_polyline, resample_open, chaikin, walk, pass_darts, Raster,
                  lifted_heights, rest_heights, arc_heights)


def plan_reroute2(P, z, ex, Bsnap, Asnap, kind, hl, spacing):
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
        def room_at(sc):
            i = min(np.searchsorted(S, sc % total, side='right') - 1, len(P) - 1)
            dd, jj = tree.query(P[i], k=min(60, len(P)))
            sep = np.abs(S[jj] - S[i]) % total; sep = np.minimum(sep, total - sep)
            far = dd[sep > 3 * spacing]
            return far.min() if len(far) else 1.0
        def roomy(s0, s1, from_end):
            """endpoint of the moving arc: close to the arc's first/last pass, but with room."""
            ln = (s1 - s0) % total
            best, bs = None, None
            for dsp in (2.5, 3.5, 5.0, 7.0, 9.0):
                d = dsp * spacing
                if d > 0.6 * ln:
                    d = 0.5 * ln
                sc = (s1 - d) if from_end else (s0 + d)
                sc %= total
                sc_score = min(room_at(sc), 3 * spacing) - 0.12 * d
                if best is None or sc_score > best:
                    best, bs = sc_score, sc
            return bs
        sa = roomy(sprev, sfirst, True)
        sb = roomy(slast, snext, False)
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
        f0, f1 = pos / cnt, (pos + 1) / cnt
        if rev:
            f0, f1 = 1 - f1, 1 - f0
        gate_pts.append(dict(Q=Q, f0=f0, f1=f1, s0=u))
    # order gates along the new arc (newarc order)
    old_arc, arc_idx = sub_polyline(P, S, total, sa, sb)
    rest, rest_idx = sub_polyline(P, S, total, sb, sa)
    return dict(sa=sa, sb=sb, typ=typ, old_arc=old_arc, arc_idx=arc_idx, rest=rest, rest_idx=rest_idx,
                gates=gate_pts, newarc=newarc,
                rest_cross=[c for c in range(ex['n']) if c not in arc_G])


# ---------------------------------------------------------------- helpers
def crossing_points(P, ex, which=None):
    D = np.roll(P, -1, axis=0) - P
    out = {}
    for s, c, kind, i, t in ex['passes']:
        if kind == 'over' and (which is None or c in which):
            out[c] = P[i] + t * D[i]
    return out


def seg_cross_count(A, B, closedB=False):
    """number of proper intersections between open polyline A and polyline B; also returns points."""
    a0, a1 = A[:-1], A[1:]
    if closedB:
        b0, b1 = B, np.roll(B, -1, axis=0)
    else:
        b0, b1 = B[:-1], B[1:]
    loA, hiA = np.minimum(a0, a1), np.maximum(a0, a1)
    loB, hiB = np.minimum(b0, b1), np.maximum(b0, b1)
    # KD prefilter by midpoints
    ma, mb = (a0 + a1) / 2, (b0 + b1) / 2
    ra = np.linalg.norm(a1 - a0, axis=1).max() if len(a0) else 0
    rb = np.linalg.norm(b1 - b0, axis=1).max() if len(b0) else 0
    lst = cKDTree(mb).query_ball_point(ma, (ra + rb) / 2 + 1e-12)
    I = np.array([i for i, l in enumerate(lst) for _ in l], int)
    J = np.array([j for l in lst for j in l], int)
    if len(I) == 0:
        return 0, np.zeros((0, 2))
    d1 = a1[I] - a0[I]; d2 = b1[J] - b0[J]; r = b0[J] - a0[I]
    den = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    ok = np.abs(den) > 1e-15
    t = np.where(ok, (r[:, 0] * d2[:, 1] - r[:, 1] * d2[:, 0]) / np.where(ok, den, 1), -1)
    u = np.where(ok, (r[:, 0] * d1[:, 1] - r[:, 1] * d1[:, 0]) / np.where(ok, den, 1), -1)
    m = ok & (t >= 0) & (t < 1) & (u >= 0) & (u < 1)
    pts = a0[I[m]] + t[m][:, None] * d1[m]
    return int(m.sum()), pts


def self_cross_count(A):
    n = 0
    N = len(A)
    if N < 4:
        return 0
    c, pts = seg_cross_count(A, A)
    # remove trivial adjacent hits: recount properly
    a0, a1 = A[:-1], A[1:]
    cnt = 0
    for i in range(len(a0)):
        for j in range(i + 2, len(a0)):
            pass
    return c


def self_crossings(A):
    a0, a1 = A[:-1], A[1:]
    M = len(a0)
    ma = (a0 + a1) / 2
    r = np.linalg.norm(a1 - a0, axis=1).max()
    pr = cKDTree(ma).query_pairs(r + 1e-12, output_type='ndarray')
    if len(pr) == 0:
        return 0
    I, J = pr[:, 0], pr[:, 1]
    keep = np.abs(I - J) > 1
    I, J = I[keep], J[keep]
    d1 = a1[I] - a0[I]; d2 = a1[J] - a0[J]; rr = a0[J] - a0[I]
    den = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    ok = np.abs(den) > 1e-15
    t = np.where(ok, (rr[:, 0] * d2[:, 1] - rr[:, 1] * d2[:, 0]) / np.where(ok, den, 1), -1)
    u = np.where(ok, (rr[:, 0] * d1[:, 1] - rr[:, 1] * d1[:, 0]) / np.where(ok, den, 1), -1)
    return int((ok & (t >= 0) & (t < 1) & (u >= 0) & (u < 1)).sum())


# ---------------------------------------------------------------- gates
def choose_gate(g, P, S, total, rest_pts, rest_s, Xr, sp):
    """the point of the gate edge (inside its sub-interval) with the most room."""
    Q = g['Q']
    d = np.linalg.norm(np.diff(Q, axis=0), axis=1); cs = np.concatenate([[0], np.cumsum(d)])
    Lq = cs[-1]
    f0, f1 = g['f0'], g['f1']
    m = 0.12 * (f1 - f0)
    fr = np.linspace(f0 + m, f1 - m, 31)
    tree = cKDTree(rest_pts)
    best = None
    for f in fr:
        t = f * Lq
        q = np.array([np.interp(t, cs, Q[:, 0]), np.interp(t, cs, Q[:, 1])])
        sq = (g['s0'] + t) % total
        dX = min([np.linalg.norm(q - x) for x in Xr] + [10.0])
        idx = tree.query_ball_point(q, 8 * sp)
        dS = 8 * sp
        if idx:
            idx = np.array(idx)
            dd = np.abs(rest_s[idx] - sq) % total; dd = np.minimum(dd, total - dd)
            far = dd > 4 * sp
            if far.any():
                dS = np.linalg.norm(rest_pts[idx[far]] - q, axis=1).min()
        score = min(dX, 1.3 * dS) - 0.05 * sp * abs(f - (f0 + f1) / 2) / max(f1 - f0, 1e-9)
        if best is None or score > best[0]:
            i = min(np.searchsorted(cs, t, side='right') - 1, len(Q) - 2)
            tg = Q[i + 1] - Q[i]; tg = tg / max(np.linalg.norm(tg), 1e-15)
            best = (score, q, tg, dX, dS)
    score, q, tg, dX, dS = best
    nrm = np.array([-tg[1], tg[0]])
    r = float(np.clip(0.42 * min(dX, dS), 0.5 * sp, 2.0 * sp))
    return dict(g=q, n=nrm, r=r, room=min(dX, dS))


# ---------------------------------------------------------------- routing
def cost_field(ras, O, Xr, sp, A=4.0, B=30.0):
    free = ~O
    dS = ndimage.distance_transform_edt(free) * ras.h
    M = np.ones(O.shape, bool)
    for x in Xr:
        M[ras.cell(x)] = False
    dX = ndimage.distance_transform_edt(M) * ras.h
    cost = 1.0 + A * (sp / (dS + 0.3 * sp)) ** 2 + B * np.exp(-(dX / (2.5 * sp)) ** 2)
    return np.where(free, cost, np.inf)


def thin(cells, ras, step=2.0):
    pts = np.array([ras.point(c) for c in cells])
    if len(pts) <= 2:
        return pts
    keep = [0]
    for i in range(1, len(pts) - 1):
        if np.linalg.norm(pts[i] - pts[keep[-1]]) >= step * ras.h:
            keep.append(i)
    keep.append(len(pts) - 1)
    return pts[keep]


def route_through2(ras, rest, a_pt, a_dir, gates, b_pt, b_dir, Xr, sp, flip=()):
    O = ras.obstacles([rest])
    cost = cost_field(ras, O, Xr, sp)
    def first_free(p, dvec):
        for k in range(3, 16):
            c = ras.cell(p + dvec * k * ras.h)
            if not O[c]:
                return c
        return None
    cur = first_free(np.asarray(a_pt), a_dir)
    end = first_free(np.asarray(b_pt), -b_dir)
    if cur is None or end is None:
        return None
    pts = [np.asarray(a_pt)]
    for gi, gt in enumerate(gates):
        e1 = gt['g'] - gt['n'] * gt['r']; e2 = gt['g'] + gt['n'] * gt['r']
        c1, c2 = ras.cell(e1), ras.cell(e2)
        if O[c1] or O[c2]:
            return None
        cst = cost.copy(); cst[cur] = 1.0
        m = MCP_Geometric(cst)
        cum, _ = m.find_costs([cur])
        f1, f2 = cum[c1], cum[c2]
        if not (np.isfinite(f1) or np.isfinite(f2)):
            return None
        first = f1 <= f2
        if gi in flip:
            first = not first
        (ce, pe, cx, px) = (c1, e1, c2, e2) if first else (c2, e2, c1, e1)
        if not np.isfinite(cum[ce]):
            return None
        pts += list(thin(m.traceback(ce), ras)[1:-1])
        pts += [pe, gt['g'], px]
        cur = cx
    cst = cost.copy(); cst[cur] = 1.0; cst[end] = 1.0
    m = MCP_Geometric(cst)
    cum, _ = m.find_costs([cur], [end])
    if not np.isfinite(cum[end]):
        return None
    pts += list(thin(m.traceback(end), ras)[1:-1])
    pts.append(np.asarray(b_pt))
    return np.array(pts)


def relax_route(route, gates, rest, Xr, sp, iters=80, step=0.35):
    """elastic band: smooth the route and push it away from the rest and its crossings.
    gate segments and endpoints stay fixed; the number of crossings with the rest is kept."""
    L = np.sum(np.linalg.norm(np.diff(route, axis=0), axis=1))
    R = resample_open(route, max(10, int(L / (sp / 2))))
    fixed = np.zeros(len(R), bool); fixed[:3] = True; fixed[-3:] = True
    for gt in gates:
        fixed |= np.linalg.norm(R - gt['g'], axis=1) < 0.8 * gt['r']
    ng = len(gates)
    def valid(Rt):
        c, _ = seg_cross_count(Rt, rest)
        return c == ng and self_crossings(Rt) == 0
    if not valid(R):
        return None
    rd = resample_open(rest, max(10, int(np.sum(np.linalg.norm(np.diff(rest, axis=0), axis=1)) / (sp / 3))))
    tree = cKDTree(rd)
    XX = np.array(Xr) if len(Xr) else np.zeros((0, 2))
    a = step
    for it in range(iters):
        lap = np.zeros_like(R); lap[1:-1] = R[:-2] + R[2:] - 2 * R[1:-1]
        F = np.zeros_like(R)
        lst = tree.query_ball_point(R, 3 * sp)
        dmin = np.full(len(R), 3 * sp)
        for i, l in enumerate(lst):
            if fixed[i] or not l:
                continue
            dv = R[i] - rd[l]; d = np.linalg.norm(dv, axis=1) + 1e-12
            F[i] += (((3 * sp - d) / d)[:, None] * dv).sum(0) / max(1, len(l) ** 0.5)
            dmin[i] = d.min()
        for x in XX:
            dv = R - x; d = np.linalg.norm(dv, axis=1) + 1e-12
            m = (d < 4 * sp) & ~fixed
            F[m] += (2.0 * (4 * sp - d[m]) / d[m])[:, None] * dv[m]
        fn = np.linalg.norm(F, axis=1, keepdims=True)
        F = F / np.maximum(1.0, fn / (0.5 * sp))
        dsp = a * (0.5 * lap + 0.5 * F)
        cap = 0.3 * dmin
        nr = np.linalg.norm(dsp, axis=1)
        dsp *= np.minimum(1.0, cap / np.maximum(nr, 1e-15))[:, None]
        dsp[fixed] = 0
        Rt = R + dsp
        if valid(Rt):
            R = Rt; a = min(step, a * 1.2)
        else:
            a *= 0.5
            if a < 0.02:
                break
    return R
