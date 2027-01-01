"""The twist region of a 4-move as a ribbon: two edges, between which the two strands change places at the crossings.
region() finds it in a picture; make() gives every state of the 4-move; shape() chooses a form without other crossings."""
import math
import numpy as np
from scipy.spatial import cKDTree
import fastgeom
import anim_build2 as A
from geom import extract, cumlen, zprofile
from move import sub_polyline, resample_open
from record import isomorphism

SP, NU, unit = A.SP, 48, A.unit
perp = lambda v: np.array([-v[1], v[0]])
smooth01 = lambda x: (lambda t: t * t * t * (10 - 15 * t + 6 * t * t))(np.clip(x, 0, 1))


def all_isomorphisms(A_, B_):
    from record import _bfs_code
    (na, aa), (nb, ab) = A_, B_; ca, oa, _ = _bfs_code(na, aa, 0, 0)
    for s in range(nb if na == nb else 0):
        for r in (0, 2):
            cb, ob, _ = _bfs_code(nb, ab, s, r)
            if cb == ca:
                yield dict(zip(oa, ob))


def strands(P, z, B, tw):
    """the two strands of the twist region (as runs of passes), with the crossings in the same order on both.  If the diagram
    has symmetries, there are several choices (with the same result of the 4-move): the one with the shortest faces is taken"""
    ex = extract(P, z); ps = ex['passes']; m = len(ps); k = len(tw); total = cumlen(P)[0][-1]; cand = []
    Ts = {frozenset(g[B[2].index(l)] for l in tw) for g in all_isomorphisms(B[:2], (ex['n'], ex['adj']))}; assert Ts
    for T in Ts:
        runs = [ks for ks in ([(i + j) % m for j in range(k)] for i in range(m)) if {ps[q][1] for q in ks} == T]
        for a in runs:
            for b in runs:
                if not set(a) & set(b):
                    ca, cb = [ps[q][1] for q in a], [ps[q][1] for q in b]
                    if ca == cb or ca == cb[::-1]:
                        ln = sum((ps[r[-1]][0] - ps[r[0]][0]) % total for r in (a, b)); cand.append((round(ln, 9), a, (b if ca == cb else b[::-1]), ca == cb))
    if not cand:
        raise RuntimeError('twist region not found')
    _, a, b, par = min(cand); return ex, a, b, par


def interp(t, x, Q):
    return np.stack([np.interp(t, x, Q[:, 0]), np.interp(t, x, Q[:, 1])], 1)


def match(a, b, n=NU):
    """points of two curves with common ends that lie opposite each other (dynamic time warping), n + 1 on each"""
    a, b = resample_open(a, n + 1), resample_open(b, n + 1); d = np.linalg.norm(a[:, None] - b[None], axis=2) ** 2; N = n + 1; c = np.full((N, N), np.inf); c[0, 0] = 0
    for i in range(N):
        for j in range(N):
            if i or j:
                c[i, j] = d[i, j] + min(c[i - 1, j] if i else np.inf, c[i, j - 1] if j else np.inf, c[i - 1, j - 1] if i and j else np.inf)
    i = j = n; w = [(i, j)]
    while i or j:
        i, j = min(((i - 1, j - 1), (i - 1, j), (i, j - 1)), key=lambda q: c[q] if min(q) >= 0 else np.inf); w.append((i, j))
    w = np.array(w[::-1], float); k = 5
    w = np.stack([np.convolve(np.r_[[q[0]] * k, q, [q[-1]] * k], np.ones(2 * k + 1) / (2 * k + 1), 'valid') for q in w.T], 1); w[0] = 0; w[-1] = n
    x = np.linspace(0, len(w) - 1, N); ia, ib = (np.interp(x, np.arange(len(w)), w[:, q]) for q in (0, 1)); r = np.arange(N)
    return interp(ia, r, a), interp(ib, r, b)


def smooth(X, n):                                                # the ends stay
    X = X.copy()
    for _ in range(n):
        X[1:-1] += 0.45 * ((X[:-2] + X[2:]) / 2 - X[1:-1])
    return X


def region(P, z, B, tw, sizemax=9.0):
    """M: the midline, H: half of the vector from one edge to the other, u: equal to i at the i-th crossing; M1, H1: the same,
    smoothed, and without the zeros of H at the crossings; c, R: centre and radius of the disk"""
    ex, ra, rb, par = strands(P, z, B, tw); ps = ex['passes']; m = len(ps); S = cumlen(P)[0]; total = S[-1]; k = len(tw)
    def ends(r):
        fwd = (r[1] - r[0]) % m == 1; sg = 1 if fwd else -1; f, l = r[0], r[-1]; pr, nx = (f - sg) % m, (l + sg) % m
        ga, gb = ((ps[f][0] - ps[pr][0]) * sg) % total, ((ps[nx][0] - ps[l][0]) * sg) % total
        return fwd, (ps[f][0] - sg * min(0.45 * ga, 4 * SP)) % total, (ps[l][0] + sg * min(0.45 * gb, 4 * SP)) % total
    (fa, a0, a1), (fb, b0, b1) = ends(ra), ends(rb); ka = [a0] + [ps[q][0] for q in ra] + [a1]; kb = [b0] + [ps[q][0] for q in rb] + [b1]
    piece = lambda f, x, y: sub_polyline(P, S, total, x, y)[0] if f else sub_polyline(P, S, total, y, x)[0][::-1]
    SA, SB, ci = [], [], []
    for i in range(k + 1):
        qa, qb = piece(fa, ka[i], ka[i + 1]), piece(fb, kb[i], kb[i + 1])
        n = int(np.clip(max(np.linalg.norm(np.diff(q, axis=0), axis=1).sum() for q in (qa, qb)) / (0.3 * SP), 24, 400)); ci.append(n)
        a, b = match(qa, qb, n) if 0 < i < k else (resample_open(qa, n + 1), resample_open(qb, n + 1)); SA.append(a[:-1]); SB.append(b[:-1])
    SA, SB = np.vstack(SA + [a[-1:]]), np.vstack(SB + [b[-1:]])
    ci = np.cumsum(ci)[:-1]                                      # the indices of the crossings
    for i in ci:                                                 # exactly the same crossing points
        SA[i] = SB[i] = (SA[i] + SB[i]) / 2
    ea, eb = (a1 if fa else a0), (b1 if fb else b0); ba, bb = (a0 if fa else a1), (b0 if fb else b1)
    r1, i1 = sub_polyline(P, S, total, ea, bb); r2, i2 = sub_polyline(P, S, total, eb, ba); rest = np.vstack([r1, r2])
    sgn = np.where(np.searchsorted(ci, np.arange(len(SA)), 'right') % 2 == 0, 1.0, -1.0)
    M, H = (SA + SB) / 2, (SA - SB) / 2 * sgn[:, None]; M1 = smooth(M, 60); T = np.gradient(M1, axis=0)
    nn = np.stack([-T[:, 1], T[:, 0]], 1) / np.maximum(np.linalg.norm(T, axis=1), 1e-12)[:, None]; nn = nn if (nn * H).sum() > 0 else -nn
    w0 = 0.9 * SP; small = np.clip(1 - np.linalg.norm(H, axis=1) / w0, 0, 1)[:, None]; small[0] = small[-1] = 0; H1 = smooth(H + small * w0 * nn, 40)
    ell = np.r_[0, np.cumsum(np.linalg.norm(np.diff(M1, axis=0), axis=1) + 1e-9)]; room = cKDTree(rest).query(M1)[0]; edge = np.minimum(ell, ell[-1] - ell)
    mid = np.median(ell[ci]); val = np.minimum(np.minimum(room, 1.4 * edge), sizemax * SP) - 0.12 * np.abs(ell - mid)
    rad = lambda i: float(min(0.86 * room[i], 1.3 * edge[i], sizemax * SP)); ic = int(np.argmax(val)); R = rad(ic); v = val.copy(); cs = []
    while len(cs) < 4 and v.max() > -1e8:                         # some places for the disk, far from each other
        i = int(np.argmax(v)); v[np.abs(ell - ell[i]) < 3 * SP] = -1e9
        if not cs or rad(i) > 4.2 * SP:
            cs.append((ell[i], M1[i], rad(i)))
    over = [ps[q][2] == 'over' for q in ra]
    assert all(over[i] != over[i + 1] for i in range(k - 1)); zz = lambda i: z[np.array(i, int)] if len(i) else np.zeros(0)
    return dict(k=k, li=ell[ci], A=SA, B=SB, M1=M1, H1=H1, ell=ell, lc=ell[ic], c=M1[ic], R=float(R), r1=(r1, zz(i1)), r2=(r2, zz(i2)), fa=fa, fb=fb,
                eta=1.0 if over[0] else -1.0, straight=1.0, rel=0.36, win=0.75, places=cs)


def make(g, tau, spin):
    """the curve.  tau from 0 to 1/2: the zeros of the ribbon are opened; tau from 1/2 to 1: the crossings slide along the ribbon
    into the disk, where the ribbon becomes straight.  spin from 0 to 1: the two full turns of one end of the band (between
    0 and 1 the band is cut there).  With spin = 1 and tau from 1 to 0: the strands after the move (k = 2)"""
    k, ell = g['k'], g['ell']; L = ell[-1]; t1, t2 = min(1.0, 2 * tau), max(0.0, 2 * tau - 1); h = 0.62 * g['R']; a, b = g['lc'] - h, g['lc'] + h
    s = np.unique(np.r_[ell[(ell < a) | (ell > b)], np.linspace(a, b, 60 * k + 8)]); li = g['li']
    s = s[np.abs(s[:, None] - li[None]).min(1) > 1e-9]           # the common points of the two strands are not vertices
    tgt = a + (np.arange(k) + 0.5) / k * 2 * h; xi = (1 - t2) * li + t2 * tgt; gp = np.r_[2 * xi[0], np.diff(xi), 2 * (L - xi[-1])]
    hw = [(1 - t2) * min(gp[i] / 2, gp[i + 1] / 2, 1.6 * SP) + t2 * h / k for i in range(k)]     # half the length of a crossing on the ribbon
    ph = sum(np.clip((s - x + w) / (2 * w), 0, 1) for x, w in zip(xi, hw)) * math.pi * (k - 4 * spin) / k     # the angle; the crossings: 1/2, 3/2, ... of pi
    M, H = interp(s, ell, g['M1']), interp(s, ell, g['H1'])
    if t2:
        f = lambda x: interp(np.array([x]), ell, g['M1'])[0]
        ta = unit(f(g['lc'] + 0.6 * h) - f(g['lc'] - 0.6 * h)); nv = perp(ta); nv = nv if nv @ H[int(np.argmin(np.abs(s - g['lc'])))] > 0 else -nv
        w = t2 * (1 - smooth01((np.abs(s - g['lc']) - h) / (g['win'] * h)))[:, None]
        M = M + w * g['straight'] * (g['c'] + (s - g['lc'])[:, None] * ta - M); H = (1 - w) * H + w * min(g['rel'] * g['R'], 2.6 * SP) * nv
    off = np.cos(ph)[:, None] * H; PA, PB = M + off, M - off
    if t1 < 1:
        PA, PB = (1 - t1) * interp(s, ell, g['A']) + t1 * PA, (1 - t1) * interp(s, ell, g['B']) + t1 * PB
    zz = 0.95 * g['eta'] * np.sin(ph); zA, zB = zz.copy(), -zz                 # (heights above 1.15 are drawn as lifted arcs)
    ib = int(np.searchsorted(s, b - 1e-12)); sg = np.cos(k * math.pi); fin = sg * H[ib]; gap = 0 < spin < 1 and np.linalg.norm(off[ib] - fin) > 0.12 * np.linalg.norm(fin)
    if 0 < spin < 1:                                              # behind the cut nothing turns
        e = np.arange(len(s)) > ib; PA[e], PB[e] = M[e] + sg * H[e], M[e] - sg * H[e]; zA[e] = zB[e] = 0.0
    out, zs, hl, cut, second = [], [], [], [], []
    def strand(Q, zq, fwd, s_):
        c2 = np.zeros(len(Q), bool)
        if gap:                                                 # the fixed end of the cut
            Q = np.vstack([Q[:ib + 1], (M[ib] + s_ * fin)[None], Q[ib + 1:]]); zq = np.r_[zq[:ib + 1], 0, zq[ib + 1:]]; c2 = np.zeros(len(Q), bool); c2[ib] = True
        if not fwd:
            Q, zq, c2 = Q[::-1], zq[::-1], np.r_[c2[:-1][::-1], False]
        out.append(Q[:-1]); zs.append(zq[:-1]); hl.append(np.ones(len(Q) - 1, bool)); cut.append(c2[:-1]); second.append(np.full(len(Q) - 1, s_ < 0))
    def rest(r):
        Q, zq = r; zq = np.r_[0, zq, 0] if len(zq) == len(Q) - 2 else np.zeros(len(Q))
        out.append(Q[:-1]); zs.append(zq[:-1]); hl.append(np.zeros(len(Q) - 1, bool)); cut.append(np.zeros(len(Q) - 1, bool)); second.append(np.zeros(len(Q) - 1, bool))
    strand(PA, zA, g['fa'], 1.0); rest(g['r1'] if g['fa'] else g['r2'])
    strand(PB, zB, g['fb'], -1.0); rest(g['r2'] if g['fa'] else g['r1'])
    g['second'] = np.concatenate(second)                         # the points on the strand B (drawn in blue)
    return np.vstack(out), np.concatenate(zs), np.concatenate(hl), np.concatenate(cut)


def rough(g):
    """how bad the picture of the band looks: sharp corners, and strands that nearly touch outside the crossings"""
    bad = 0.0
    for sp in (0.0, 1.0):
        Q, zq, hl, _ = make(g, 1.0, sp); near = np.linalg.norm(Q - g['c'], axis=1) < 2.2 * g['R']; Q = np.vstack([Q, Q[:1]]); d = np.linalg.norm(np.diff(Q, axis=0), axis=1); S = np.r_[0, np.cumsum(d)]
        t = np.arange(0, S[-1], 0.25 * SP); X = interp(t, S, Q); v = np.roll(X, -3, 0) - X; w = X - np.roll(X, 3, 0); a = np.degrees(np.abs(np.arctan2(v[:, 0] * w[:, 1] - v[:, 1] * w[:, 0], (v * w).sum(1))))
        nr = np.linalg.norm(X - g['c'], axis=1) < 2.2 * g['R']; bad += np.sort(a[nr])[-12:].mean() / 60
        I, T, J, U = fastgeom.intersections(X); C = X[I] if len(I) else np.zeros((1, 2)); far = cKDTree(C).query(X)[0] > 1.6 * SP; id_ = np.flatnonzero(nr & far)
        if len(id_) > 1:
            D, K = cKDTree(X).query(X[id_], k=24); gap = np.minimum(np.abs(K - id_[:, None]), len(X) - np.abs(K - id_[:, None])); D = np.where(gap > 14, D, np.inf); bad += max(0.0, 1.6 - D.min() / SP)
    return bad


def shape(g, n):
    """choose the place and the form of the band: no frame of the deformation has another number of crossings, the diagram
    after the two full turns has the right number, and the picture is smooth"""
    best = None; k = g['k']
    for pl in g['places']:
        g['lc'], g['c'], g['R'] = pl
        for st in (1.0, 0.6, 0.3, 0.0):
            for win in (1.8, 1.2, 0.75):
                for rel in (0.36, 0.28):
                    g['straight'], g['rel'], g['win'] = st, rel, win; q = rough(g) + 5 * (0.36 - rel) + 0.12 * max(0.0, 6 - g['R'] / SP)
                    if (best is None or q < best[0]) and count(make(g, 1.0, 1.0)[0]) == n - k + abs(k - 4) and all(count(make(g, t, 0.0)[0]) == n for t in np.linspace(0, 1, 25)):
                        best = (q, pl, st, rel, win)
    if best is None:
        return False
    g['rough'], (g['lc'], g['c'], g['R']), g['straight'], g['rel'], g['win'] = best; return True


def count(Q, rng=np.random.default_rng(1)):
    """the number of crossings (after a tiny perturbation, since the two strands share the crossing points)"""
    return len(fastgeom.intersections(Q + 1e-6 * SP * rng.normal(size=Q.shape))[0])


def levels(a, b, n=40, h=None):
    """a, b: two arcs with common ends that bound an empty disk.  Arcs in this disk from b to a, without common points: the level
    curves of the harmonic function that is 1 on a and 0 on b (exponentially small in the far parts of the disk: its logarithm is used)"""
    from matplotlib.path import Path
    from scipy.sparse import coo_matrix, csc_matrix
    from scipy.sparse.linalg import spsolve
    from skimage.measure import find_contours
    poly = np.vstack([a, b[::-1]]); lo, hi = poly.min(0), poly.max(0); h = h or max(SP / 5, (hi - lo).max() / 420); lo = lo - 3 * h
    sh = tuple(np.ceil((hi - lo) / h).astype(int) + 4); X, Y = np.meshgrid(np.arange(sh[0]), np.arange(sh[1]), indexing='ij'); pts = np.stack([X.ravel(), Y.ravel()], 1) * h + lo
    ins = Path(poly).contains_points(pts); den = lambda q: resample_open(q, max(20, int(4 * np.linalg.norm(np.diff(q, axis=0), axis=1).sum() / h)))
    da, db = cKDTree(den(a)).query(pts)[0], cKDTree(den(b)).query(pts)[0]; val = (da < db).astype(float)
    free = ins & (np.minimum(da, db) > 0.35 * h); idx = -np.ones(len(pts), int); idx[free] = np.arange(free.sum()); N = free.sum(); rhs = np.zeros(N); I, J, V = [np.arange(N)], [np.arange(N)], [np.full(N, 4.0)]
    f = np.flatnonzero(free)
    for d in (1, -1, sh[1], -sh[1]):
        g = f + d; m = free[g]; I.append(np.flatnonzero(m)); J.append(idx[g[m]]); V.append(np.full(m.sum(), -1.0)); rhs[~m] += val[g[~m]]
    x = spsolve(csc_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(N, N)), rhs); F = np.where(val > 0, 1.0, 1e-60); F[f] = np.maximum(x, 1e-60); F = np.log10(F).reshape(sh); near = ins | (np.minimum(da, db) < 1.6 * h)
    F = np.where(near.reshape(sh), F, np.nan); out = []
    bot = max(-40.0, float(np.log10(max(x.min(), 1e-60))) + 0.05)
    for t in np.r_[np.arange(bot, -0.3, 0.12), np.log10([0.5, 0.55, 0.6, 0.65, 0.7, 0.75, 0.8, 0.84, 0.88, 0.91, 0.93, 0.95, 0.965, 0.98])]:
        c = find_contours(F, t)
        if c:
            c = max(c, key=len) * h + lo; c = c if np.linalg.norm(c[0] - a[0]) < np.linalg.norm(c[-1] - a[0]) else c[::-1]; out.append((t, smooth(c, 6)))
    return out


def pull_in(P, z, B, tw, width=2.0):
    """states of the picture in which, in every face between two crossings of the twist region, the longer edge is drawn
    towards the shorter one; the last state has two almost parallel strands.  A list of (P, z, mask of the moving arc)"""
    states = []
    todo = 0; tries = 0                                          # (the crossings are numbered anew after each change)
    while todo < len(tw) - 1 and tries < 12:
        i = todo; tries += 1; ex, ra, rb, par = strands(P, z, B, tw); ps = ex['passes']; m = len(ps); S = cumlen(P)[0]; total = S[-1]
        def edge(r):
            f = (r[i + 1] - r[i]) % m == 1; x, y = (r[i], r[i + 1]) if f else (r[i + 1], r[i]); Q = sub_polyline(P, S, total, ps[x][0], ps[y][0])[0]
            return f, ps[x][0], ps[y][0], Q
        ln = lambda Q: np.linalg.norm(np.diff(Q, axis=0), axis=1).sum(); e = [edge(ra), edge(rb)]; e.sort(key=lambda q: ln(q[3])); (fa, _, _, a), (fb, s0, s1, b) = e
        if np.linalg.norm(a[0] - b[0]) > np.linalg.norm(a[0] - b[-1]):
            a = a[::-1]
        a = a.copy(); c0, c1 = (a[0] + b[0]) / 2, (a[-1] + b[-1]) / 2; a[0], a[-1] = c0, c1; b = b.copy(); b[0], b[-1] = c0, c1
        far = lambda Q: cKDTree(resample_open(a, 400)).query(resample_open(Q, 400))[0].max()
        if far(b) < 1.3 * width * SP:
            todo += 1; continue
        L = (s1 - s0) % total; d = min(1.2 * SP, 0.12 * L); rest, ri = sub_polyline(P, S, total, (s1 - d) % total, (s0 + d) % total)
        zr = np.r_[0, z[np.array(ri, int)], 0]; q0, q1 = rest[-1], rest[0]; good = []; n = B[0]
        last = None
        for t, c in levels(a, b):
            k0 = next((j for j in range(len(c)) if np.linalg.norm(c[j] - c0) > 1.5 * d), 0); k1 = next((j for j in range(len(c) - 1, -1, -1) if np.linalg.norm(c[j] - c1) > 1.5 * d), len(c) - 1)
            if k1 - k0 < 4:
                continue
            arc = np.vstack([q0[None], c[k0:k1 + 1], q1[None]]); arc = resample_open(arc, max(12, int(ln(b) / (0.5 * SP)))); Q = np.vstack([arc[:-1], rest[:-1]]); zq = np.r_[np.zeros(len(arc) - 1), zr[:-1]]
            zq[len(arc) - 1] = 0
            if last is not None and far(arc) >= width * SP and cKDTree(resample_open(last, 300)).query(resample_open(arc, 300))[0].max() < 0.5 * SP:
                continue                                         # too close to the state before
            if count(Q) == n:
                last = arc
                good.append((Q, zq, len(arc) - 1, arc))
                if far(arc) < width * SP:
                    break
        if not good or far(good[-1][3]) > 0.7 * far(b):          # nothing to gain
            todo += 1; continue
        # equal steps: how far the arc moves from one state to the next
        st = [0.0]
        for p, q in zip(good, good[1:]):
            st.append(st[-1] + cKDTree(resample_open(p[3], 300)).query(resample_open(q[3], 300))[0].max())
        states += [(Q, zq, np.r_[np.ones(k, bool), np.zeros(len(Q) - k, bool)], x) for (Q, zq, k, arc), x in zip(good, st)]
        Q, zq = good[-1][:2]; ex = extract(Q, zq); P, z = Q, zprofile(Q, ex['passes'], ex['total']); assert A.iso_ok(P, z, B), 'pull_in: another diagram'
        states[-1] = (P, z) + states[-1][2:]; todo = 0
    return states, P, z
