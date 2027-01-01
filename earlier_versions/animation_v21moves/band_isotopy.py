"""The introduction of the animation: from the standard picture of the figure-eight knot to a given picture of the
double of a 4-crossing diagram (with one half twist), by a planar isotopy.  family() makes the frames and checks every one.

A picture of a double (a diagram with 34 passes that runs twice along a 4-crossing diagram, with one half twist) has
17 faces between its two strands.  On each of them, a harmonic function v is computed that is +1 on one strand and -1 on
the other one.  The curves v = lam and v = -lam, for 0 < lam <= 1, form a diagram that is isotopic in the plane to the
given one: in a face where the band crosses itself, the two functions of the two branches map the face
diffeomorphically onto a square (the theorem of Rado, Kneser and Choquet), so their level curves cross exactly once.
The curves v = 0 form a diagram of the companion.
"""
import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates, binary_dilation, gaussian_filter1d
from scipy.interpolate import PchipInterpolator
from skimage.draw import polygon2mask
from skimage.measure import find_contours
import fastgeom
from geom import extract, extract_track, zprofile, cumlen, code
from record import _bfs_code


# ---------------------------------------------------------------- the standard picture
def bezier(p0, p1, p2, p3, n=40):
    t = np.linspace(0, 1, n)[:, None]; p0, p1, p2, p3 = map(np.array, (p0, p1, p2, p3))
    return (1 - t) ** 3 * p0 + 3 * (1 - t) ** 2 * t * p1 + 3 * (1 - t) * t ** 2 * p2 + t ** 3 * p3


def clasp_picture(n=40):
    """the picture of the figure-eight knot of Figure 2 of the paper (a clasp above two half twists), with the same
    curves as the TikZ code of the paper: a closed polyline and heights (+1 over, -1 under near the crossings)"""
    tw, th, yt = 0.25, 0.5, 1.0; bez = lambda *p: bezier(*p, n=n)
    vh = lambda y: (bez((-tw, y), (-tw, y + .5 * th), (tw, y + .5 * th), (tw, y + th)), bez((-tw, y + th), (-tw, y + .5 * th), (tw, y + .5 * th), (tw, y)))
    hh = lambda x, y: (bez((x, y - tw), (x + .5 * th, y - tw), (x + .5 * th, y + tw), (x + th, y + tw)), bez((x, y + tw), (x + .5 * th, y + tw), (x + .5 * th, y - tw), (x + th, y - tw)))
    (v1u, v1d), (v2u, v2d), (h1u, h1d), (h2u, h2d) = vh(0), vh(.5), hh(-.5, yt + 1.05), hh(0, yt + 1.05)
    inL = np.vstack([bez((-.25, yt), (-.25, yt + .3), (-.85, yt + .2), (-.85, yt + .5)), bez((-.85, yt + .5), (-.85, yt + .72), (-.7, yt + .8), (-.5, yt + .8))[1:]])
    outL = np.vstack([bez((-.5, yt + 1.3), (-1.1, yt + 1.3), (-1.5, yt + .9), (-1.5, yt + .2)), bez((-1.5, yt + .2), (-1.5, -.95), (-.25, -.8), (-.25, 0))[1:]])
    inR, outR = inL * [-1, 1], outL * [-1, 1]
    parts = [(v1u, -1), (v2d[::-1], 1), (inL, 0), (h1u, -1), (h2d, 1), (inR[::-1], 0), (v2u[::-1], -1), (v1d, 1), (outR[::-1], 0),
             (h2u[::-1], -1), (h1d[::-1], 1), (outL, 0)]
    return np.vstack([p[:-1] for p, _ in parts]), np.concatenate([np.full(len(p) - 1, float(h)) for p, h in parts])


# ---------------------------------------------------------------- diagrams in the plane
def edge_points(P, ex, k, n=None, h=None):
    """the points of the edge after the pass k, from one crossing point to the next one"""
    S = cumlen(P)[0]; tot = S[-1]; sp = [p[0] for p in ex['passes']]; m = len(sp); Pc = np.r_[P, P[:1]]
    l = (sp[(k + 1) % m] - sp[k]) % tot; t = sp[k] + np.linspace(0, l, n or max(4, int(l / h) + 1))
    return np.stack([np.interp(t % tot, S, Pc[:, 0]), np.interp(t % tot, S, Pc[:, 1])], 1)


def faces(P, ex):
    """the faces of the picture: (area with sign, darts, edges); the edge -1 - k is the edge k run backwards"""
    ps = ex['passes']; m = len(ps); adj = ex['adj']
    out = {(p[1], ex['slot_out'][(p[1], p[2])]): k for k, p in enumerate(ps)}
    inn = {(p[1], ex['slot_in'][(p[1], p[2])]): k for k, p in enumerate(ps)}
    left, res = set(adj), []
    while left:
        d = min(left); ds, es, pts = [], [], []
        while d in left:
            left.remove(d); ds.append(d); e = out[d] if d in out else -1 - ((inn[d] - 1) % m); es.append(e)
            q = edge_points(P, ex, e if e >= 0 else -1 - e, n=24); pts.append(q[:-1] if e >= 0 else q[::-1][:-1])
            t = adj[d]; d = (t[0], (t[1] + 1) % 4)
        Q = np.vstack(pts); res.append((0.5 * np.sum(Q[:, 0] * np.roll(Q[:, 1], -1) - np.roll(Q[:, 0], -1) * Q[:, 1]), ds, es))
    return res


def planar_isomorphisms(PA, exA, PB, exB):
    """the isomorphisms of the two diagrams on the sphere that map the outer face of the picture A to that of B, as maps
    of darts.  The pictures are isotopic in the plane exactly if there is one."""
    oa = set(max(faces(PA, exA), key=lambda f: f[0])[1]); ob = set(max(faces(PB, exB), key=lambda f: f[0])[1])
    if exA['n'] != exB['n']:
        return []
    ca, orda, ra = _bfs_code(exA['n'], exA['adj'], 0, 0); res = []
    for s in range(exB['n']):
        for r in (0, 2):
            cb, ordb, rb = _bfs_code(exB['n'], exB['adj'], s, r)
            if cb == ca:
                cm = dict(zip(orda, ordb)); g = lambda d, cm=cm, rb=rb: (cm[d[0]], (d[1] - ra[d[0]] + rb[cm[d[0]]]) % 4)
                if {g(d) for d in oa} == ob:
                    res.append(g)
    return res


def angle_morph(Q0, Q1, n):
    """n closed curves from Q0 to Q1 (the same number of points): the lengths and the directions of the segments are
    interpolated, so the curvature at each point stays between the curvatures of Q0 and Q1, up to the small correction
    that closes the curve.  The result has to be checked; it is not always an isotopy."""
    turn = lambda Q: (lambda d: (np.linalg.norm(d, axis=1), np.unwrap(np.arctan2(d[:, 1], d[:, 0]))))(np.roll(Q, -1, 0) - Q)
    (l0, a0), (l1, a1) = turn(Q0), turn(Q1); a1 = a1 - 2 * math.pi * round((a1 - a0).mean() / (2 * math.pi)); out = []
    for t in np.linspace(0, 1, n):
        l, a = (1 - t) * l0 + t * l1, (1 - t) * a0 + t * a1; d = np.stack([l * np.cos(a), l * np.sin(a)], 1)
        d -= d.sum(0) * (l / l.sum())[:, None]                         # close the curve; short segments are changed little
        Q = np.r_[[[0.0, 0.0]], np.cumsum(d, 0)[:-1]]; out.append(Q + ((1 - t) * Q0.mean(0) + t * Q1.mean(0)) - Q.mean(0))
    return out


# ---------------------------------------------------------------- the band of a double
def dirichlet(mask, values):
    """the harmonic function on the cells of the mask whose neighbours outside have the given values"""
    idx = -np.ones(mask.shape, int); idx[mask] = np.arange(mask.sum()); N = int(mask.sum()); c = np.argwhere(mask)
    I, J, V, rhs = [np.arange(N)], [np.arange(N)], [np.full(N, 4.0)], np.zeros(N)
    for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        q = c + d; k = idx[q[:, 0], q[:, 1]]; inside = k >= 0
        I.append(np.nonzero(inside)[0]); J.append(k[inside]); V.append(np.full(inside.sum(), -1.0)); rhs[~inside] += values[q[~inside, 0], q[~inside, 1]]
    u = values.copy(); u[mask] = spsolve(coo_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(N, N)).tocsc(), rhs)
    return u


def band(P, z, levels, h):
    """P, z: a picture of a double.  Returns a dict with
      'core': the points of the curves v = 0, face after face, once along the band (a closed curve), and its heights;
      'A', 'B': for each level lam, the points of the curves v = lam and v = -lam with the same indices as the core
                (lam = 1: the two strands of the picture; the closed curve A[lam] followed by B[lam] is the diagram);
      'twist': the index at which the core passes the crossing of the two strands; 'over': is the strand A over there?"""
    ex = extract(P, z); ps = ex['passes']; m = len(ps); assert m == 34
    X = [p[1] for p in ps]; tw = [i for i in range(17) if X[i] == X[i + 17]]; assert len(tw) == 1, 'not the double of a diagram with one half twist'
    F = faces(P, ex); edges = lambda f: {e if e >= 0 else -1 - e for e in f[2]}
    frac = lambda Q: (lambda d: np.r_[0, np.cumsum(d)] / max(d.sum(), 1e-15))(np.linalg.norm(np.diff(Q, axis=0), axis=1))
    core, zc, A, B, starts = [], [], {l: [] for l in levels}, {l: [] for l in levels}, []
    for i in range(17):
        (f,) = [f for f in F if {i, i + 17} <= edges(f)]; assert f[0] < 0, 'the band passes through the outer face of the picture'
        ea, eb = edge_points(P, ex, i, h=h / 2), edge_points(P, ex, i + 17, h=h / 2)

        def side(k):                                         # from the strand A to the strand B, at the pass k of A
            if X[k % m] == X[(k + 17) % m]:
                return ea[:1] if k == i else ea[-1:]
            (e,) = [e for e in edges(f) if {X[e], X[(e + 1) % m]} == {X[k % m], X[(k + 17) % m]} and e not in (i, i + 17)]
            q = edge_points(P, ex, e, h=h / 2); return q if X[e] == X[k % m] else q[::-1]
        en, exi = side(i), side(i + 1)
        pts = np.vstack([ea, exi, eb[::-1], en[::-1]])
        s_val = np.r_[frac(ea), np.ones(len(exi)), frac(eb)[::-1], np.zeros(len(en))]
        v_val = np.r_[np.ones(len(ea)), 1 - 2 * frac(exi) if len(exi) > 1 else [0.0], -np.ones(len(eb)), (1 - 2 * frac(en))[::-1] if len(en) > 1 else [0.0]]
        lo = pts.min(0) - 3 * h; shp = tuple(np.ceil((pts.max(0) - lo) / h).astype(int) + 4)
        mask = polygon2mask(shp, (pts - lo) / h)
        G = np.stack(np.meshgrid(np.arange(shp[0]), np.arange(shp[1]), indexing='ij'), -1) * h + lo
        near = cKDTree(pts).query(G)[1]
        s_f, v_f = dirichlet(mask, s_val[near]), dirichlet(mask, v_val[near]); ok = binary_dilation(mask, iterations=2)
        l = max(np.linalg.norm(np.diff(q, axis=0), axis=1).sum() for q in (ea, eb)); n = max(6, int(l / (2 * h))); sj = (np.arange(n) + 0.5) / n

        def level(lam):
            if abs(lam) >= 1:
                q = ea if lam > 0 else eb; return np.stack([np.interp(sj, frac(q), q[:, 0]), np.interp(sj, frac(q), q[:, 1])], 1)
            best = None
            for c in find_contours(v_f, lam):
                k = np.round(c).astype(int); good = ok[np.clip(k[:, 0], 0, shp[0] - 1), np.clip(k[:, 1], 0, shp[1] - 1)]
                e_ = np.flatnonzero(np.diff(np.r_[0, good.astype(int), 0]))
                for a_, b_ in zip(e_[::2], e_[1::2]):
                    if best is None or b_ - a_ > len(best):
                        best = c[a_:b_]
            sv = map_coordinates(s_f, best.T, order=1); q = best * h + lo
            if sv[0] > sv[-1]:
                sv, q = sv[::-1], q[::-1]
            # the ends of the level curve lie on the two sides of the face
            t0 = (1 - lam) / 2; ends = [w[0] if len(w) == 1 else np.array([np.interp(t0, frac(w), w[:, 0]), np.interp(t0, frac(w), w[:, 1])]) for w in (en, exi)]
            keep = (sv > 0.02) & (sv < 0.98); sv = np.r_[0.0, np.maximum.accumulate(sv[keep]), 1.0]; q = np.vstack([ends[0], q[keep], ends[1]])
            return np.stack([np.interp(sj, sv, q[:, 0]), np.interp(sj, sv, q[:, 1])], 1)
        starts.append(sum(len(c) for c in core)); core.append(level(0.0))
        twice = sum(1 for j in range(17) if {j, j + 17} <= edges(f)) == 2
        zc.append(np.full(n, (1.0 if ps[i][2] == 'over' else -1.0) if twice else 0.0))
        for lam in levels:
            A[lam].append(level(lam)); B[lam].append(level(-lam))
    return dict(core=np.vstack(core), zcore=np.concatenate(zc), A={l: np.vstack(A[l]) for l in levels}, B={l: np.vstack(B[l]) for l in levels},
                twist=starts[tw[0]], over=ps[tw[0]][2] == 'over', ex=ex)


# ---------------------------------------------------------------- the frames of the introduction
def at(Q, s):
    """the points of the closed curve Q at the arclengths s"""
    S = cumlen(Q)[0]; Qc = np.r_[Q, Q[:1]]; s = np.asarray(s) % S[-1]
    return np.stack([np.interp(s, S, Qc[:, 0]), np.interp(s, S, Qc[:, 1])], 1)


def frame_of(Q):
    T = np.roll(Q, -1, 0) - np.roll(Q, 1, 0); T /= np.linalg.norm(T, axis=1)[:, None]
    return T, np.stack([-T[:, 1], T[:, 0]], 1)


def height_from(Q, P, z, over=8):
    """heights for the points Q, which lie on the curve P with the heights z"""
    u = np.arange(len(P) * over) / over; i = u.astype(int); f = u - i; Pc = np.r_[P, P[:1]]; zc = np.r_[z, z[:1]]
    return (zc[i] * (1 - f) + zc[i + 1] * f)[cKDTree(Pc[i] * (1 - f)[:, None] + Pc[i + 1] * f[:, None]).query(Q)[1]]


def tracked(frames, ex, what):
    """the diagrams of the frames, read off one after the other (the crossings are followed from frame to frame);
    every frame must have the diagram of the first one"""
    c0 = code(ex); out = []
    for k, Q in enumerate(frames):
        ex = extract_track(Q, ex); assert ex is not None and code(ex) == c0, f'{what}: the frame {k} has another diagram'
        out.append(ex)
    return out


def smooth(C, sigma, h=0.002):
    """the closed curve C, smoothed along its length (sigma is a length); the points keep their places along the curve"""
    if sigma < h / 4:
        return C
    S = cumlen(C)[0]; n = int(S[-1] / h); U = gaussian_filter1d(at(C, np.arange(n) * S[-1] / n), sigma / (S[-1] / n), axis=0, mode='wrap')
    x = S[:-1] / S[-1] * n; i = x.astype(int) % n; f = (x - np.floor(x))[:, None]
    return U[i] * (1 - f) + U[(i + 1) % n] * f


def band_faces(Q, ex, h=0.004):
    """the faces between the two strands of a picture of a double (34 passes): the faces that have the edge after the
    pass i and the edge after the pass i + 17 on their boundary, as polygons"""
    m = len(ex['passes']); assert m == 34; out = []
    for area, darts, es in faces(Q, ex):
        E = {e if e >= 0 else -1 - e for e in es}
        if area < 0 and any(i + 17 in E for i in E):
            out.append(np.vstack([(lambda q: q[:-1] if e >= 0 else q[::-1][:-1])(edge_points(Q, ex, e if e >= 0 else -1 - e, h=h)) for e in es]))
    return out


def family(P, z, box, start=None, n_split=36, n_morph=150, n_widen=90, lam0=0.2, sigma=0.18, delta=0.02, delta0=0.006, window=0.035,
           ease=lambda x: x * x * (3 - 2 * x), log=print):
    """P, z: a picture of the double of a 4-crossing diagram of the figure-eight knot, with one half twist.
    box: (lower left corner, upper right corner) of the region in which the first picture is placed.
    start: the first picture.  'companion': the smoothed curve in the middle between the two strands of the given
    picture, so the double does not move as a whole.  None: the standard picture of the figure-eight knot (a clasp above
    two half twists), placed in the box.  (K, zK): a curve with heights that is isotopic in the plane to the companion.
    Returns the stages of a planar isotopy, each a list of frames dict(P, z, core, zcore, band, twist, gap), where gap is
    the distance of the two strands (away from the half twist, at the narrow places):
      'knot':  one frame, the first picture (P is a 4-crossing diagram);
      'split': its double with one half twist; the distance of the two strands grows from 2 delta0 to 2 delta;
      'morph': the double is moved in the plane until its companion lies as in the given picture;
      'widen': the two strands move apart; the last frame is the given picture (with other points on the same curve).
    In every frame from 'split' on, P is a curve with the diagram of the given picture (this is checked: the crossings
    are followed from frame to frame, starting at the given picture)."""
    exS = extract(P, z); NL = 40; levels = [round(x, 4) for x in np.linspace(lam0, 1.0, NL + 1)]
    R = band(P, z, levels, 0.0025); N = len(R['core'])
    sm = smooth
    sig = lambda lam: sigma * min(1.0, (1 - lam) / 0.45)             # the thin doubles are smoothed, the given picture is not

    def level(lam):
        x = (lam - lam0) / (1 - lam0) * NL; i = min(int(x), NL - 1); f = x - i; a, b = levels[i], levels[i + 1]
        return sm(np.vstack([(1 - f) * R['A'][a] + f * R['A'][b], (1 - f) * R['B'][a] + f * R['B'][b]]), sig(lam))
    # ---- 'widen', computed from the given picture backwards
    lams = [1 - (1 - lam0) * ease(j / (n_widen - 1)) for j in range(n_widen)]
    wid = [level(l) for l in lams]
    ex1 = extract(wid[0], height_from(wid[0], P, z)); isos = planar_isomorphisms(wid[0], ex1, P, exS)
    assert len(isos) == 1, 'the level 1 is not the given picture'
    exw = tracked(wid, ex1, 'widen'); cw = [sm(R['core'], sig(l)) for l in lams]
    exc = extract(R['core'], R['zcore']); assert exc['n'] == 4
    excw = tracked(cw, tracked([sm(R['core'], s) for s in np.linspace(0, sig(lams[0]), 8)], exc, 'core')[-1], 'core')
    A1, B1 = wid[-1][:N], wid[-1][N:]; core = (A1 + B1) / 2
    exc = tracked([(1 - f) * cw[-1] + f * core for f in np.linspace(0, 1, 5)], excw[-1], 'core')[-1]
    # ---- the standard picture, in a parameter that is uniform on the core
    if isinstance(start, str) and start == 'companion':            # the companion where it lies in the given picture
        K, zK = core.copy(), zprofile(core, exc['passes'], exc['total'])
    else:
        K, zK = clasp_picture(300) if start is None else start; lo, hi = map(np.asarray, box)
        K = (K - (K.min(0) + K.max(0)) / 2) * min((hi - lo) / (K.max(0) - K.min(0) + 2 * delta)) + (lo + hi) / 2
    exK = extract(K, zK); m = 8

    def passes():
        (g,) = planar_isomorphisms(core, exc, K, exK); idx = {(p[1], p[2]): k for k, p in enumerate(exK['passes'])}
        return [idx[(g((p[1], 0))[0], p[2])] for p in exc['passes']]
    pi = passes()
    if not all((pi[(k + 1) % m] - pi[k]) % m == 1 for k in range(m)):       # the other direction
        K, zK = K[::-1].copy(), zK[::-1].copy(); exK = extract(K, zK); pi = passes()
    assert all((pi[(k + 1) % m] - pi[k]) % m == 1 for k in range(m))
    sc = np.array([p[0] for p in exc['passes']]); Lc = exc['total']; Lk = exK['total']
    sk = np.unwrap(np.array([exK['passes'][j][0] for j in pi]) * 2 * math.pi / Lk) * Lk / (2 * math.pi)
    phi = PchipInterpolator(np.r_[sc - Lc, sc, sc + Lc], np.r_[sk - Lk, sk, sk + Lk])   # crossings to crossings
    M = 2400; u = np.arange(M) / M * Lc; coreu = at(core, u); Q0 = at(K, phi(u))
    ki = np.interp(u, cumlen(core)[0], np.arange(N + 1)); i = np.minimum(ki.astype(int), N - 1); f = (ki - i)[:, None]
    lap = lambda X, Y: (lambda Xc: Xc[i] * (1 - f) + Xc[i + 1] * f)(np.r_[X, Y[:1]])    # the strand X ends where Y begins
    Au = lap(A1, B1); kt = int(round(np.interp(R['twist'], np.arange(N + 1), cumlen(core)[0]) / Lc * M))
    Tc, Nc = frame_of(coreu); a1 = ((Au - coreu) * Tc).sum(1); b1 = ((Au - coreu) * Nc).sum(1); kk = np.arange(M)
    ch = np.flatnonzero(np.sign(b1[1:]) != np.sign(b1[:-1])); assert len(ch) == 1 and abs(ch[0] - kt) < 60, 'the strands of the thin level'
    kt = int(ch[0]) + 1; sg = np.sign(b1[0])                           # the strands cross between the indices kt - 1 and kt

    def double(Q, t, d):
        """the strands at the distance d on both sides of Q for t = 0, and as in the thin level for t = 1"""
        T, Nn = frame_of(Q); S = cumlen(Q)[0][:-1]
        b = (1 - t) * np.where(kk < kt, sg, -sg) * d * np.abs(np.tanh((S - (S[kt - 1] + S[kt]) / 2) / window)) + t * b1
        return np.vstack([Q + t * a1[:, None] * T + b[:, None] * Nn, Q - t * a1[:, None] * T - b[:, None] * Nn])
    ts = [ease(j / (n_morph - 1)) for j in range(n_morph)]
    cm = angle_morph(Q0, coreu, n_morph) if all(abs(t - j / (n_morph - 1)) < 1e-12 for j, t in enumerate(ts)) else None
    if cm is None:
        fine = angle_morph(Q0, coreu, 4 * n_morph + 1)               # the same curves at the eased times
        x = np.array(ts) * 4 * n_morph; i0 = np.minimum(x.astype(int), 4 * n_morph - 1)
        cm = [(1 - (x_ - i_)) * fine[i_] + (x_ - i_) * fine[i_ + 1] for x_, i_ in zip(x, i0)]
    mor = [double(Q, t, delta) for Q, t in zip(cm, ts)]
    assert np.abs(mor[-1] - np.vstack([Au, lap(B1, A1)])).max() < 1e-9
    exm = tracked(mor[::-1], exw[-1], 'morph')[::-1]; excm = tracked(cm[::-1], exc, 'core')[::-1]
    spl = [double(Q0, 0.0, delta0 + (delta - delta0) * ease(j / (n_split - 1))) for j in range(n_split)]
    exs = tracked(spl[::-1], exm[0], 'split')[::-1]
    assert code(excm[0]) == code(exK), 'the standard picture and the core have different diagrams'
    log(f'introduction: {len(spl)} + {len(mor)} + {len(wid)} frames, each with the diagram of the given picture; twist at the index {kt} of {M}')

    def fr(Q, ex, c, exc_, n):
        k0 = kt if n == M else R['twist']; far = np.abs((np.arange(n) - k0 + n / 2) % n - n / 2) > 0.04 * n
        return dict(P=Q, z=zprofile(Q, ex['passes'], ex['total']), core=c, zcore=zprofile(c, exc_['passes'], exc_['total']),
                    band=band_faces(Q, ex), twist=c[k0], gap=float(np.percentile(np.linalg.norm(Q[:n] - Q[n:], axis=1)[far], 2)))
    knot = dict(P=Q0, z=zprofile(Q0, excm[0]['passes'], excm[0]['total']), core=None, zcore=None, band=None, twist=Q0[kt])
    return dict(knot=[knot], split=[fr(Q, e, Q0, excm[0], M) for Q, e in zip(spl, exs)],
                morph=[fr(Q, e, c, ec, M) for Q, e, c, ec in zip(mor, exm, cm, excm)],
                widen=[fr(Q, e, c, ec, N) for Q, e, c, ec in zip(wid[::-1], exw[::-1], cw[::-1], excw[::-1])])
