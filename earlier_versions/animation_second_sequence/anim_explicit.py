"""The animation of the explicit sequence of the paper, part 1: the motion.

    python3 build_explicit_chain.py            # explicit_frames.pkl
    python3 anim_explicit.py WORKDIR           # writes WORKDIR/part_00.pkl ... part_28.pkl (resumable)
    python3 embed_arcs.py WORKDIR              # keeps the moving arc embedded in every frame
    python3 render_explicit.py WORKDIR         # part 2: draws the frames; English and Japanese captions

The geometry (routes, 4-moves, tidying) is that of anim_build2.py; every state is compared with the diagram of the
explicit sequence.  Part 0 is the introduction: a diagram of the figure-eight knot, its double, and two R3 moves to D_1 (see intro).
Parts 1 to 27 are the 27 four-moves, each with its Reidemeister moves.  Part 28 is the end.
A part is a list of records; a record contains the curve, the camera and the captions of one frame.
"""
import sys, os, math, pickle, time, inspect, warnings
warnings.filterwarnings('ignore')
import fastgeom
import numpy as np
import anim_build2 as A
from geom import extract_track
import move2
from relax2 import relax2
from geom import extract, zprofile, cumlen, resample
from record import isomorphism
from quality import quality, fmt

ease = A.ease

# ---------------------------------------------------------------- captions: (English, Japanese)
KIND = {
    'R1': (('R1: remove a kink', 'The red loop has one crossing; it can be shrunk away.'),
           ('R1：ねじれをほどく', '赤いループの交点は 1 つだけ．縮めて消してよい')),
    'R2': (('R2: separate two arcs', 'The red arc is over at both crossings of a face with two edges; it can be lifted off.'),
           ('R2：重なった 2 本の弧を外す', '赤い弧は 2 つの交点でともに上を通る．持ち上げて外してよい')),
    'R3': (('R3: slide an arc across a crossing', 'The red arc is the top or the bottom arc of a triangle; it slides to the other side of the opposite crossing.'),
           ('R3：弧を交点の向こう側へすべらせる', '赤い弧は三角形の 3 本のうち一番上か一番下．交点の反対側へ移してよい')),
    'R2+': (('R2, in the direction that adds crossings', 'The red arc is put over a neighboring arc. This is the only move of the sequence that adds crossings by R2.'),
            ('R2（交点を増やす向き）', '赤い弧を隣の弧の上に重ねる．交点を増やす R2 は，列全体でこの 1 回だけ')),
}
TIDY = {
    '形を整える（平面上の変形）': 'Tidying (an isotopy of the plane)',
    '交点の数と上下関係は変わらない．見やすい配置に動かすだけ': 'The crossings and their over/under information do not change.',
    '動かす前に場所を空ける（平面上の変形）': 'Making room before the move (an isotopy of the plane)',
    '整形': 'tidying',
}
RED, BLUE, MUTED = A.R.RED, A.R.BLUE, A.R.MUTED
RATE = {'R1': 0.75, 'R2': 0.65, 'R3': 0.6, 'R3 again': 0.5, 'R2+': 0.95}      # share of the frames that is kept


def both(t):
    """a caption as (English, Japanese); the captions set by anim_build2 are Japanese strings"""
    return t if isinstance(t, tuple) else (TIDY.get(t, t), t)


class Recorder(A.Movie):
    def __init__(self):
        super().__init__(None, render=False)
        self.rec = []; self.rate = 1.0; self.acc = 0.0; self.keep = None

    def meta(self):
        b = self.badge
        return (both(self.title), both(self.sub), both(self.right), None if b is None else (both(b[0]), b[1]))

    def body(self, P, z, hl=None, cut=None, glow=None, cam=None):
        cam = cam or self.cam
        f = lambda a: None if a is None else np.packbits(np.asarray(a, bool))
        return dict(P=P.astype(np.float32), z=z.astype(np.float32), hl=f(hl), cut=f(cut), glow=f(glow),
                    c=np.array(cam.c, float), s=float(cam.s))

    def tick(self):
        self.acc += self.rate
        if self.acc >= 1 - 1e-9:
            self.acc -= 1
            return True
        return False

    def frame(self, P, z, hl=None, cut=None, focus=None, fw=0.0, tint=None, tint_a=0.0, rings=(), smooth=0.2,
              glow=None, glow_a=0.0, blend=None):
        self.cam.update(P, smooth=smooth, focus=focus, fw=fw)
        self.count += 1
        if not self.tick():
            return
        r = self.body(P, z, hl, cut, glow)
        r.update(glow_a=float(glow_a), tint=None if tint is None or tint_a <= 0.01 else tint.astype(np.float32), tint_a=float(tint_a),
                 rings=[(np.array(g[0]), float(g[1]), float(g[2]) if len(g) > 2 else 1.0) for g in rings], meta=self.meta())
        s_full = self.cam.target(P.min(0), P.max(0))[1]
        r['inset'] = float(np.clip((self.cam.s / s_full - 1.15) / 0.25, 0, 1))
        if blend is not None:
            (P2, z2, hl2, cut2, glow2), tb = blend
            r['blend'] = (self.body(P2, z2, hl2, cut2, glow2), float(tb))
        self.rec.append(r)

    def crossfade(self, P1, z1, P2, z2, k=24):
        cam2 = A.R.Camera(); cam2.update(P2, smooth=1.0)
        for i in range(k):
            r = self.body(P1, z1)
            r.update(glow_a=0.0, tint=None, tint_a=0.0, rings=[], meta=self.meta(), inset=0.0,
                     blend=(self.body(P2, z2, cam=cam2), ease((i + 1) / k)))
            self.rec.append(r); self.count += 1
        self.cam = cam2


# ---------------------------------------------------------------- the R2 move that adds crossings
_plan = move2.plan_reroute2


def plan(P, z, ex, B, Aft, kind, hl, sp):
    if kind != 'R2+':
        return _plan(P, z, ex, B, Aft, kind, hl, sp)
    walk, pass_darts = move2.walk, move2.pass_darts
    total = ex['total']; S, L = cumlen(P); passes = ex['passes']; m = len(passes)
    nA, adjA, labA = Aft
    g = isomorphism(B[:2], (ex['n'], ex['adj'])); assert g is not None
    lab2G = {B[2][c]: g((c, 0))[0] for c in range(B[0])}
    pidx = {(p[1], p[2]): k for k, p in enumerate(passes)}
    old = lambda c: labA[c] in lab2G
    X = labA.index(hl[0])
    out = [walk(adjA, (X, sl), lambda d, k: old(d)) for sl in (1, 3)]       # along the over strand, both ways
    line = [x for x in reversed(out[0][:-1])] + [(X, 'over')] + out[1][:-1]
    ends = [out[0][-1], out[1][-1]]
    ks = [pidx[(lab2G[labA[c]], k)] for c, k in ends]
    if (ks[1] - ks[0]) % m != 1:
        ks.reverse(); line.reverse()
    assert (ks[1] - ks[0]) % m == 1 and len(line) == 2
    s0, s1 = passes[ks[0]][0], passes[ks[1]][0]; ln = (s1 - s0) % total
    edges = []
    for c, _ in line:
        e = [walk(adjA, (c, sl), lambda d_, k: old(d_)) for sl in (0, 2)]
        order = [x for x in reversed(e[1][:-1])] + [(c, 'under')] + e[0][:-1]
        i2, i1 = [pidx[(lab2G[labA[q[-1][0]]], q[-1][1])] for q in (e[1], e[0])]
        rev = (i1 - i2) % m != 1
        u, v = (passes[i1][0], passes[i2][0]) if rev else (passes[i2][0], passes[i1][0])
        pos, cnt = order.index((c, 'under')), len(order)
        edges.append((u, v, cnt - 1 - pos if rev else pos))
    # the place where the two edges are closest: only a short piece of the arc moves
    u, v = edges[0][:2]; assert edges[1][:2] == (u, v) and {edges[0][2], edges[1][2]} == {0, 1}
    E, _ = move2.sub_polyline(P, S, total, (s0 + 0.2 * ln) % total, (s1 - 0.2 * ln) % total); E = move2.resample_open(E, 200)
    Q, _ = move2.sub_polyline(P, S, total, u, v); Qr = move2.resample_open(Q, 401)
    lq = np.linalg.norm(np.diff(Q, axis=0), axis=1).sum(); w = min(5 * sp / lq, 0.3)
    dist = np.linalg.norm(E[:, None] - Qr[None], axis=2); f = np.linspace(0, 1, 401)
    dist[:, (f < w + 0.05) | (f > 0.95 - w)] = np.inf
    ie, iq = np.unravel_index(np.argmin(dist), dist.shape)
    se = s0 + ln * (0.2 + 0.6 * ie / 199); h = min(5 * sp, 0.18 * ln)
    sa, sb = (se - h) % total, (se + h) % total
    gates = [dict(Q=Q, f0=f[iq] - w if p == 0 else f[iq] + 0.3 * w, f1=f[iq] - 0.3 * w if p == 0 else f[iq] + w, s0=u) for _, _, p in edges]
    arc, ai = move2.sub_polyline(P, S, total, sa, sb)
    rest, ri = move2.sub_polyline(P, S, total, sb, sa)
    return dict(sa=sa, sb=sb, typ='over', old_arc=arc, arc_idx=ai, rest=rest, rest_idx=ri, gates=gates,
                newarc=line, rest_cross=list(range(ex['n'])))


A.plan_reroute2 = plan
move2.plan_reroute2 = plan

# An R3 move can be shown with the top arc or with the bottom arc of the triangle.  move2 always takes the top arc if it
# can; if there is no route for it (for example, if the arc continues directly to the edge that it has to cross), the
# bottom arc is taken.
_src = inspect.getsource(_plan); assert _src.count("for typ in ('over', 'under'):") == 1
_ns = dict(vars(move2)); exec(_src.replace("for typ in ('over', 'under'):", "for typ in ('under', 'over'):"), _ns)
_top, _bottom, _elem = _plan, _ns['plan_reroute2'], A.plan_elem


def plan_elem(P, z, B, Aft, kind, hl):
    global _plan
    err = None
    for f in ((_top, _bottom) if kind == 'R3' else (_top,)):
        _plan = f
        try:
            r = _elem(P, z, B, Aft, kind, hl)
        except Exception as e:
            err, r = e, None
        if r is not None:
            return r
    if err is not None:
        raise err
    return None


A.plan_elem = plan_elem


# ---------------------------------------------------------------- an R3 move shown with the middle arc
_a = """        for typ in ('over', 'under'):
            ks = sorted(pidx[(lab2G[l], typ)] for l in X)"""
_src3 = inspect.getsource(_top); assert _src3.count(_a) == 1
_ns3 = dict(vars(move2))
exec(_src3.replace(_a, """        for typ in ('middle',):
            up = [pidx[(lab2G[l], 'over')] for l in X]; dn = [pidx[(lab2G[l], 'under')] for l in X]
            ks = [k for k in up if (k + 1) % m in dn or (k - 1) % m in dn]
            ks = [(k, j) for k in up for j in dn if (j - k) % m in (1, m - 1) and passes[k][1] != passes[j][1]]
            ks = [q for q in ks if _face(passes, ex, q, [lab2G[l] for l in X])]
            ks = [ks[0][0], ks[0][1], ks[0][0]]"""), _ns3)


def _face(passes, ex, q, tri):
    """is the edge between the two consecutive passes an edge of the triangle with these crossings?"""
    k, j = q; m = len(passes); a, b = (k, j) if (j - k) % m == 1 else (j, k)
    s = (passes[a][1], ex['slot_out'][(passes[a][1], passes[a][2])])
    for d in (1, -1):
        t, f = s, []
        for _ in range(3):
            f.append(t[0]); u = ex['adj'][t]; t = (u[0], (u[1] + d) % 4)
        if t == s and set(f) == set(tri):
            return True
    return False


_ns3['_face'] = _face
MIDDLE = (('R3: slide the middle arc across a crossing', 'The red arc is the middle arc of a triangle; it stays below one of the other two arcs and above the other one.'),
          ('R3：真ん中の弧を交点の向こう側へすべらせる', '赤い弧は三角形の 3 本のうちの真ん中．一方の弧の下，他方の弧の上を通ったまま動く'))


def clear(Q, zq, k):
    """The first k points are the moving arc, at height 0.  The motion is an isotopy if the arc does not meet itself and
    meets the rest only at points with a height that is clearly above or below 0 (the rest does not move)."""
    I, T, J, U = fastgeom.intersections(Q); zc = np.r_[zq, zq[:1]]
    for i, t, j, u in zip(I, T, J, U):
        a, b = i < k, j < k
        if a and b or (a != b and abs((zc[j] * (1 - u) + zc[j + 1] * u) if a else (zc[i] * (1 - t) + zc[i + 1] * t)) < 0.3):
            return False
    return True


def sweep(o, r, n):
    """n + 1 curves from o to r with the same ends that stay in the region between o and r: level curves of the harmonic
    function that is 0 on o and 1 on r, spaced so that equal areas are swept in equal times.  None if o and r meet."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    from scipy.spatial import cKDTree
    from scipy.ndimage import binary_dilation
    from skimage.measure import find_contours
    from skimage.draw import polygon2mask
    if move2.seg_cross_count(o[2:-2], r[2:-2])[0]:
        return None
    h = A.SP / 4; lo = np.minimum(o.min(0), r.min(0)) - 6 * h; hi = np.maximum(o.max(0), r.max(0)) + 6 * h
    shp = tuple(np.ceil((hi - lo) / h).astype(int) + 1)
    inside = polygon2mask(shp, (np.vstack([o, r[::-1][1:-1]]) - lo) / h)
    G = np.stack(np.meshgrid(*(np.arange(k) for k in shp), indexing='ij'), -1) * h + lo
    fine = lambda c: move2.resample_open(c, max(50, int(np.linalg.norm(np.diff(c, axis=0), axis=1).sum() / (h / 2))))
    u = (cKDTree(fine(r)).query(G)[0] < cKDTree(fine(o)).query(G)[0]).astype(float)
    idx = -np.ones(shp, int); idx[inside] = np.arange(inside.sum()); N = int(inside.sum())
    I, J, V, rhs = [np.arange(N)], [np.arange(N)], [np.full(N, 4.0)], np.zeros(N)
    c = np.argwhere(inside)
    for d in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        q = c + d; k = idx[q[:, 0], q[:, 1]]; m = k >= 0
        I.append(np.nonzero(m)[0]); J.append(k[m]); V.append(np.full(m.sum(), -1.0)); rhs[~m] += u[q[~m, 0], q[~m, 1]]
    x = spsolve(coo_matrix((np.concatenate(V), (np.concatenate(I), np.concatenate(J))), shape=(N, N)).tocsc(), rhs)
    u[inside] = x; out = [o]; near = binary_dilation(inside, iterations=2)
    for lv in np.quantile(x, np.arange(1, n) / n):
        best = None                                       # the longest piece inside the region
        for q in find_contours(u, float(np.clip(lv, 1e-9, 1 - 1e-9))):
            k = np.round(q).astype(int); ok = near[k[:, 0], k[:, 1]]
            if np.allclose(q[0], q[-1]) and not ok.all():
                i = int(np.argmin(ok)); q, ok = np.roll(q[:-1], -i, axis=0), np.roll(ok[:-1], -i)
            e = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
            for i, j in zip(e[::2], e[1::2]):
                if best is None or j - i > len(best):
                    best = q[i:j]
        q = best * h + lo
        if np.linalg.norm(q[0] - o[0]) + np.linalg.norm(q[-1] - o[-1]) > np.linalg.norm(q[-1] - o[0]) + np.linalg.norm(q[0] - o[-1]):
            q = q[::-1]
        q = q[(np.linalg.norm(q - o[0], axis=1) > 3 * h) & (np.linalg.norm(q - o[-1], axis=1) > 3 * h)]
        q = move2.resample_open(np.vstack([o[:1], q, o[-1:]]), len(o))
        for _ in range(4):
            q[1:-1] += 0.25 * (q[:-2] + q[2:] - 2 * q[1:-1])
        out.append(q)
    return out + [r]


def plan_middle(P, z, B, Aft, hl):
    """returns (old arc, new route, rest, heights) or None; only the crossings with the two other arcs may be met"""
    sp = A.SP; ex = extract(P, z); passes = ex['passes']; m = len(passes); total = ex['total']
    p = _ns3['plan_reroute2'](P, z, ex, B, Aft, 'R3', hl, sp)
    S = cumlen(P)[0]; rest, old = p['rest'], p['old_arc']; ridx = np.array(p['rest_idx'], int)
    Xr = list(move2.crossing_points(P, ex, set(p['rest_cross'])).values())
    gates = [A.choose_gate(g, P, S, total, P[ridx], S[ridx], Xr, sp) for g in p['gates']]
    g = isomorphism(B[:2], (ex['n'], ex['adj'])); tri = {g((B[2].index(l), 0))[0] for l in hl}
    inarc = {c for c in range(ex['n']) if c not in p['rest_cross']}
    (vertex,) = tri - inarc
    cr = np.r_[0, np.cumsum(np.linalg.norm(np.diff(rest, axis=0), axis=1))]          # arclength on the rest, from sb
    pos = lambda s: (s - p['sb']) % total
    zr = A.rest_heights(p, z); up = zr.copy()
    for (c_new, kind), gt in zip(p['newarc'], gates):
        sg = 1.0 if kind == 'under' else -1.0                                       # the other arc is over: raise it
        kb = [k for k in range(m) if passes[k][1] == vertex and passes[k][2] == ('over' if sg > 0 else 'under')]
        # the other arc passes the vertex once; there it is over the third arc if it is the top arc
        kb = kb[0]
        side = 1 if passes[(kb + 1) % m][1] in inarc else -1                         # where the red arc is now
        q = pos(passes[kb][0]); far = lambda k: pos(passes[k % m][0])
        a, b = far(kb + side), far(kb + 2 * side)
        gd = float(cr[np.argmin(np.linalg.norm(rest - gt['g'], axis=1))]); e = far(kb - side)
        wrap = lambda x: (x - q + total / 2) % total - total / 2                     # signed distance from the vertex
        d = side * np.array([wrap(x) for x in cr])
        h1, h2 = abs(wrap(a)), abs(wrap(a)) + 0.5 * abs((b - a + total / 2) % total - total / 2)
        l1 = abs(wrap(gd)); l2 = l1 + 0.6 * max(abs(wrap(e)) - l1, 1e-6)
        w = np.interp(d, [-l2, -l1, h1, h2], [0, 1, 1, 0], left=0, right=0)
        w = w * w * (3 - 2 * w)
        up = np.where(w > 0, sg * np.maximum(sg * up, 0) * (1 - w) + sg * w + np.minimum(sg * up, 0) * sg * (1 - w), up)
    a_dir, b_dir = A.unit(old[1] - old[0]), A.unit(old[-1] - old[-2]); best = None
    for div in (3.0, 4.0, 6.0):
        route = move2.route_through2(A.Raster(P, sp, div=div, dil=1), rest, old[0], a_dir, gates, old[-1], b_dir, Xr, sp)
        if route is None:
            continue
        for rt in (A.chaikin(route, 2), route):
            Rr = move2.relax_route(rt, gates, rest, Xr, sp)
            if Rr is None:
                continue
            M = max(len(Rr), len(old)); o, r = move2.resample_open(old, M), move2.resample_open(Rr, M)
            line = [(1 - t) * o + t * r for t in np.linspace(0, 1, 41)]; way = None
            for kind_ in ('line', 'sweep'):
                cur = line if kind_ == 'line' else sweep(o, r, 40)
                if cur and all(clear(np.vstack([q[:-1], rest[:-1]]), np.concatenate([np.zeros(M - 1), up[:-1]]), M - 1) for q in cur):
                    way = cur; break
            newP = np.vstack([Rr[:-1], rest[:-1]]); exn = extract(newP, np.concatenate([np.zeros(len(Rr) - 1), up[:-1]]))
            if way is None or not A.iso_ex(exn, Aft):
                continue
            zc = zprofile(newP, exn['passes'], exn['total']); q = quality(newP, zc, sp, ex=exn, near=Rr)
            if best is None or q['score'] > best['q']['score']:
                best = dict(way=way, old=o, route=r, rest=rest, zo=A.arc_heights(p, z), zr=zr, up=up, newP=newP, zc=zc, nR=len(Rr), q=q)
        if best and best['q']['score'] > 0.8:
            break
    return best


def loops(P, z, B, Aft, hl):
    """neither the top arc nor the bottom arc of the triangle can be moved as one arc"""
    ex = extract(P, z)
    for f in (_top, _bottom):
        try:
            f(P, z, ex, B, Aft, 'R3', hl, A.SP); return False
        except Exception:
            pass
    return True


def do_middle(mv, P, z, B, Aft, hl, tag):
    base = max(A.LSCALE, A.scale_of(P, B[0]))
    for tidy_ in (0, 1, 2):
        for f in (1.0, 1.4, 2.0):
            P, z, _ = A.renorm(mv, P, z, B[0], base * f)
            try:
                pl = plan_middle(P, z, B, Aft, hl)
            except Exception as e:
                A.say('  middle arc:', tag, repr(e)); pl = None
            if pl is not None:
                break
        if pl is not None:
            break
        P, z = A.show_relax(mv, P, z, steps_=48, frames=14, rep=3.5, xlong=8.0, title='動かす前に場所を空ける（平面上の変形）')
    if pl is None:
        return None
    A.say(f'  {tag}: shown with the middle arc')
    o, r, rest, M = pl['old'], pl['route'], pl['rest'], len(pl['old'])
    lin = np.linspace(0, 1, M); zo = np.interp(lin, np.linspace(0, 1, len(pl['zo'])), pl['zo'])
    zc, nR = pl['zc'], pl['nR']; za = np.interp(lin, np.linspace(0, 1, nR - 1), zc[:nR - 1]); zcr = np.concatenate([zc[nR - 1:], zc[:1]])
    hlm = np.r_[np.ones(M - 1, bool), np.zeros(len(rest) - 1, bool)]
    focus = A.bbox(o, r, pad=8 * A.SP, minhalf=18 * A.SP)
    focus = None if mv.zoom_gain(P, focus) < 1.5 else A.cap_zoom(mv, P, focus, 2.2); fw = 0.0 if focus is None else 1.0
    kw = dict(hl=hlm, glow=hlm, focus=focus, tint=np.vstack([o, r[::-1]]))
    st = lambda a, az, rz: (np.vstack([a[:-1], rest[:-1]]), np.concatenate([az[:-1], rz[:-1]]))
    for k in range(26):
        g = max(math.sin(math.pi * min(1.0, (k + 1) / 16)) ** 0.6 if k < 16 else 0.0, 0.55 * ease((k - 8) / 8))
        mv.frame(*st(o, zo, pl['zr']), fw=fw * ease((k + 1) / 18), tint_a=ease((k - 10) / 14), glow_a=g, **kw)
    for k in range(10):
        t = ease((k + 1) / 10); mv.frame(*st(o, (1 - t) * zo, (1 - t) * pl['zr'] + t * pl['up']), fw=fw, tint_a=1, glow_a=0.55 - 0.25 * t, **kw)
    for k in range(30):
        t = ease((k + 1) / 30); mv.frame(*st(pl['way'][int(round(40 * t))], np.zeros(M), pl['up']), fw=fw, tint_a=1, glow_a=0.3, **kw)
    for k in range(20):
        t = ease((k + 1) / 12); mv.frame(*st(r, t * za, (1 - t) * pl['up'] + t * zcr), fw=fw, tint_a=1 - ease((k + 1) / 20), glow_a=0.3 * (1 - t), **kw)
    Pn, zn = pl['newP'], zc; exn = extract(Pn, zn)
    for sp_ in (A.SP, A.SP / 2):
        rr = A.refine(Pn, exn, sp_)
        if rr is not None and A.iso_ok(rr[0], rr[1], Aft):
            Pn, zn = rr[0], rr[1]; break
    assert A.iso_ok(Pn, zn, Aft)
    return Pn, zn, focus, fw


# ---------------------------------------------------------------- the parts
def relayout(mv, P, z, D, tag):
    A.say(f'  {tag}: new layout'); mv.jumps += 1
    P2, z2 = A.geom_from(D); P2, z2 = relax2(P2, z2, steps=40, sp=A.SP)[1]
    save = (mv.title, mv.sub, mv.badge)
    mv.title = ('Redrawing the same diagram', '同じ図式を描き直す'); mv.sub = ('Only the layout changes.', '配置だけが変わる'); mv.badge = ('tidying', '整形'), MUTED
    mv.crossfade(P, z, P2, z2); mv.title, mv.sub, mv.badge = save
    return P2, z2


def reidemeister(mv, P, z, frames, end, name, right, tidy=True):
    """play the Reidemeister moves; frames as in explicit_frames.pkl; name = (English, Japanese) beginning of the title"""
    prev = None
    for j, (B, kind, hl) in enumerate(frames):
        Aft = frames[j + 1][0] if j + 1 < len(frames) else end
        en, ja = KIND[kind]; tag = f'{right[0]} {j + 1}/{len(frames)} {kind}'
        mv.title = (f'{name[0]}  ·  {en[0]}', f'{name[1]}　{ja[0]}'); mv.sub = (en[1], ja[1])
        mv.badge = (('Reidemeister', 'Reidemeister'), BLUE)
        cr = (f'{B[0]} → {Aft[0]}' if B[0] != Aft[0] else f'{B[0]}')
        mv.right = (f'{right[0]}{j + 1} of {len(frames)}      crossings {cr}', f'{right[1]}{j + 1} / {len(frames)}　　交点 {cr}')
        assert A.iso_ok(P, z, B), 'the picture is not the recorded diagram: ' + tag
        mv.rate = RATE['R3 again' if kind == 'R3' and prev == 'R3' else kind]; prev = kind
        res = A.do_elementary2(mv, P, z, B, Aft, kind, hl, tag) if not (kind == 'R3' and loops(P, z, B, Aft, hl)) else None
        if res is None and kind == 'R3':
            en, ja = MIDDLE; mv.title = (f'{name[0]}  ·  {en[0]}', f'{name[1]}　{ja[0]}'); mv.sub = (en[1], ja[1]); mv.rate = 0.75
            res = do_middle(mv, P, z, B, Aft, hl, tag)
        if res is None:
            pickle.dump((P, z, B, Aft, kind, hl), open(os.path.join(sys.argv[1], 'failed_%s.pkl' % tag.strip().replace('/', '_').replace(' ', '_')), 'wb'))
            P, z = relayout(mv, P, z, B, tag)
            res = do_middle(mv, P, z, B, Aft, hl, tag) if kind == 'R3' and loops(P, z, B, Aft, hl) else A.do_elementary2(mv, P, z, B, Aft, kind, hl, tag)
            assert res is not None, tag
        P, z, focus, fwm = res
        if Aft[0] and not tidy:
            for k in range(16):
                mv.frame(P, z, focus=focus, fw=fwm * (1 - ease((k + 1) / 16)))
        elif Aft[0]:
            P, z, q = A.tidy(mv, P, z, Aft[0], 48, 16, focus, fwm)
            A.say(f'  {tag} done: {fmt(q)}')
        else:
            P, z = resample(P, np.zeros(len(P)), A.SP)
            for k in range(14):
                mv.frame(P, z, focus=focus, fw=fwm * (1 - ease((k + 1) / 14)))
        assert A.iso_ok(P, z, Aft)
    mv.rate = 1.0
    return P, z


def intro(mv, C):
    """The introduction ends at the picture of D_1 with which the 27 moves begin.  This picture is the double of a
    4-crossing diagram of the figure-eight knot with one half twist: band_isotopy.family() gives the curve in the middle
    between its two strands and a planar isotopy from a thin double of this curve to the picture, and checks every frame.
    The frames: the diagram of the figure-eight knot where it lies in D_1, its double, the two strands move apart, D_1."""
    import band_isotopy
    D1 = C['steps'][0]['frames'][0][0]
    P0, z0 = A.geom_from(D1); P0, z0 = relax2(P0, z0, steps=80, sp=A.SP)[1]
    assert A.iso_ok(P0, z0, C['intro']['end']) and A.iso_ok(P0, z0, D1)
    body = Recorder(); body.cam = A.R.Camera(); body.cam.update(P0, smooth=1.0); cam = (body.cam.c.copy(), body.cam.s)
    F = band_isotopy.family(P0, z0, (P0.min(0), P0.max(0)), start='companion', n_morph=40, log=A.say)
    assert all(A.iso_ok(f['P'], f['z'], D1) for k in ('split', 'morph', 'widen') for f in F[k])
    SHADE = 0.9                                               # how strongly the band between the two strands is drawn

    def halo(f):                                              # the white border of the upper strand must not cover the other strand
        return float(np.clip(2 * f['gap'] * cam[1] - 2 * 4.2 - 2, 0.0, 12.0))

    def still(f, n=1, shade=SHADE, ring=0.0):
        for _ in range(n):
            r = body.body(f['P'], f['z']); r['c'], r['s'] = cam
            r.update(glow_a=0.0, tint=None, tint_a=0.0, rings=[], meta=mv.meta(), inset=0.0)
            if f.get('gap') is not None:
                r['halo'] = halo(f)
            if f['band'] is not None and shade > 0.01:
                r['band'] = ([q.astype(np.float32) for q in f['band']], float(shade))
            if ring > 0.01:
                r['mark'] = (np.array(f['twist']), 0.075, float(ring))
            mv.rec.append(r)

    lead = ('Unknotting the 2-cable of the figure-eight knot by 4-moves', '8 の字結び目の 2-ケーブルを 4-move でほどく')
    mv.title = lead; mv.badge = None; mv.right = ('crossings 4', '交点 4')
    mv.sub = ('A diagram of the figure-eight knot.', '8 の字結び目の図式')
    knot, split, morph, widen = F['knot'][0], F['split'], F['morph'], F['widen']
    still(knot, 100)
    mv.right = ('crossings 17', '交点 17')
    cable = ('Its (2,−1)-cable: two parallel strands along the knot, with one half twist%s. It runs twice along the knot.',
             '(2,−1)-ケーブル：結び目に沿う平行な 2 本の紐（半ひねり 1 個%s）．結び目に沿って 2 周する')
    mv.sub = (cable[0] % '', cable[1] % '')
    for j in range(16):                                       # the line is replaced by two lines close to each other
        t = ease((j + 1) / 16); r = body.body(knot['P'], knot['z']); r['c'], r['s'] = cam
        r.update(glow_a=0.0, tint=None, tint_a=0.0, rings=[], meta=mv.meta(), inset=0.0)
        b2 = body.body(split[0]['P'], split[0]['z']); b2['c'], b2['s'] = cam; b2['halo'] = halo(split[0]); r['blend'] = (b2, t); mv.rec.append(r)
    for j, f in enumerate(split):
        still(f, shade=SHADE * ease(j / (len(split) - 1)))
    still(split[-1], 20)
    mv.sub = (cable[0] % ' (in the circle)', cable[1] % '：円の中')
    for j in range(80):                                       # the half twist
        still(split[-1], ring=min(1.0, (j + 1) / 10, (80 - j) / 12))
    mv.sub = (cable[0] % '', cable[1] % ''); still(split[-1], 20)
    mv.sub = ('The two strands move apart. No crossing appears or disappears.', '2 本の紐の間を広げる．交点は増えも減りもしない')
    for f in morph + widen:
        still(f)
    still(widen[-1], 20)
    mv.title = ('The starting diagram', '出発図式')
    mv.sub = ('This is the starting diagram of the paper.', 'これが論文の出発図式である')
    last = dict(P=P0, z=z0, band=widen[-1]['band'])            # the same picture with the points of the frames of the moves
    still(last, 60)
    for j in range(24):
        still(last, shade=SHADE * (1 - ease((j + 1) / 24)))
    still(last, 30, shade=0.0)
    mv.sub = ('Now 27 four-moves follow, with Reidemeister moves between them.', 'ここから 27 回の 4-move と，その間の Reidemeister 移動が続く')
    still(last, 80, shade=0.0)
    mv.cam = A.R.Camera(); mv.cam.update(P0, smooth=1.0)
    mv.count += len(mv.rec)
    return P0, z0


def step(mv, P, z, C, i):
    st = C['steps'][i - 1]; fr = st['frames']; B, _, move = fr[0]; Dp = fr[1][0]
    assert A.iso_ok(P, z, B)
    mv.title = (f'Move {i}  ·  4-move', f'第 {i} 手　4-move'); mv.badge = (('4-move', '4-move'), RED)
    mv.sub = ('Bring the two red arcs together, cut them inside the dotted circle, twist by two full turns (four half twists), and reconnect.',
              '赤い 2 本の弧を近づけ，点線の円の中で切って 2 回転ひねり（半ひねり 4 個），つなぎ直す')
    mv.right = (f'{i} of 27      crossings {B[0]} → {Dp[0]}', f'{i} / 27　　交点 {B[0]} → {Dp[0]}')
    try:
        P, z, focus, fwm = A.do_fourmove2(mv, P, z, B, move, Dp, f'{i}.0')
    except (RuntimeError, AssertionError) as e:
        A.say(repr(e)); P, z = relayout(mv, P, z, B, f'{i}.0')
        P, z, focus, fwm = A.do_fourmove2(mv, P, z, B, move, Dp, f'{i}.0')
    P, z, q = A.tidy(mv, P, z, Dp[0], 120, 30, focus, fwm)
    A.say(f'  {i}.0 4-move done: {fmt(q)}')
    return reidemeister(mv, P, z, fr[1:], st['end'], (f'After move {i}', f'第 {i} 手の後'), ('', ''))


def finish(mv, P, z):
    mv.title = ('The trivial knot', '自明な結び目'); mv.badge = None; mv.right = ('crossings 0', '交点 0')
    mv.sub = ('After 27 four-moves, the 2-cable of the figure-eight knot has become the trivial knot.',
              '27 回の 4-move で，8 の字結び目の 2-ケーブルは自明な結び目になった')
    c = P.mean(0); r = np.linalg.norm(P - c, axis=1).mean()
    area = np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
    S_ = cumlen(P)[0]; ph = 2 * math.pi * S_[:-1] / S_[-1] * (1 if area > 0 else -1); a0 = math.atan2(*(P[0] - c)[::-1])
    circ = c + r * np.stack([np.cos(a0 + ph), np.sin(a0 + ph)], 1)
    for k in range(60):
        t = ease((k + 1) / 60); mv.frame((1 - t) * P + t * circ, np.zeros(len(P)))
    mv.hold(circ, np.zeros(len(P)), 90)
    return circ, np.zeros(len(P))


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True)
    last = int(sys.argv[2]) if len(sys.argv) > 2 else 28
    C = pickle.load(open('explicit_frames.pkl', 'rb'))
    A.LOGF = open(f'{out}/motion.log', 'a'); mv = Recorder(); mv.jumps = 0; P = z = None
    for k in range(last + 1):
        fn, sn = f'{out}/part_{k:02d}.pkl', f'{out}/state_{k:02d}.pkl'
        if os.path.exists(sn):
            P, z, c, s, mv.jumps = pickle.load(open(sn, 'rb')); mv.cam = A.R.Camera(); mv.cam.c, mv.cam.s = c, s
            continue
        t0 = time.time(); mv.rec = []; mv.acc = 0.0; mv.rate = 1.0
        P, z = intro(mv, C) if k == 0 else step(mv, P, z, C, k) if k <= 27 else finish(mv, P, z)
        pickle.dump(mv.rec, open(fn + '.tmp', 'wb'), protocol=5); os.replace(fn + '.tmp', fn)
        pickle.dump((P, z, mv.cam.c, mv.cam.s, mv.jumps), open(sn, 'wb'))
        A.say(f'part {k} done: {len(mv.rec)} frames, new layouts {mv.jumps}, {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
