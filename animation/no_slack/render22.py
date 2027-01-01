"""The animation of the explicit sequence of the paper, part 2: the pictures.

    python3 render_explicit.py WORKDIR [PART ...]      # WORKDIR/part_NN.pkl -> WORKDIR/{en,ja}_NN.mp4, resumable
    python3 render_explicit.py WORKDIR --join          # joins the parts to WORKDIR/fig8_cable_unknotting_{en,ja}.mp4
    python3 render_explicit.py WORKDIR --still PART FRAME OUT.png [en|ja]

Every frame is drawn once; the two languages differ only in the caption, the legend and the encoding.
"""
import math, sys, os, glob, pickle, subprocess, warnings
warnings.filterwarnings('ignore')
import fastgeom
import numpy as np
import cairocffi as cairo
import render2 as R

LANG = ('en', 'ja')
LEGEND = [('red', 'red: arc that moves in front', '赤：手前側を動かす弧'), ('shadow', 'shadow: arc lifted to the front', '影つき：手前に浮かせた弧'),
          ('pale', 'blue: arc that moves behind', '青：奥側を動かす弧'), ('tint', 'tint: between old and new place', '色の付いた領域：移動の前と後の間'),
          ('ring', 'dotted circle: disk of a 4-move', '点線の円：4-move を行う円板'), ('cross', 'crossing: under strand fades', '交点：下を通る線は薄くなる'),
          ('glow', 'yellow band: next operation', '黄色の帯：これから操作する箇所')]
PAIR = ('4-move: its two strands', '4-move：ひねる 2 本の紐')
ARROW = ('arrow: direction along the knot', '矢印：結び目に沿った向き')
X0 = R.W - 462; Y1 = R.H - R.CAP
BAND = (0.80, 0.87, 0.95)
GAP = float(__import__('os').environ.get('FM_GAP', 8.5))        # pixels on each side of the upper strand (render2 uses 6)


def arr(a):
    a.flush()                                                    # a copy: the buffer is freed together with the surface
    return np.frombuffer(a.get_data(), np.uint8).reshape(R.H, R.W, 4).copy()


def mask(b, n):
    return None if b is None else np.unpackbits(b, count=n).astype(bool)


# the two strands of a 4-move have two colours: the mask hl may have the values 0, 1 (red) and 2 (blue)
import inspect
COL = {1: R.RED, 2: (0.10, 0.36, 0.80)}
WIDE = [1.2]                                                  # how much wider the coloured strands are
_ns = dict(vars(R)); _ns['COL'] = COL; _ns['WIDE'] = WIDE
DIM = [R.INK]; _ns['DIM'] = DIM                                  # the colour of the strands that are not coloured (paler during a crossing change)
SKY, SKY_LOW, SKY_TINT = (0.02, 0.47, 0.86), (0.16, 0.56, 0.90), (0.86, 0.94, 1.0)       # an arc that moves behind the diagram
DISK = {1: ((1.0, 0.74, 0.70), R.RED), 2: ((0.68, 0.82, 1.0), (0.10, 0.36, 0.80))}
_s = inspect.getsource(R.draw_state); _a = 'col = PALE if mz[r] < -1.0 else RED'; assert _s.count(_a) == 1
_h = 'ctx.set_source_rgb(*BG); ctx.set_line_width(halo)'; assert _s.count(_h) == 1; HALO = [None]; _ns['HALO'] = HALO
HOOK = [set()]; _ns['HOOK'] = HOOK                              # crossings of a moving arc with itself in a tiny hook: no gap is drawn
SKIP = [False]; _ns['SKIP'] = SKIP                                # leave out the coloured strands
_k = "        if cut[idx[0]]:\n"; assert _s.count(_k) == 1; _s = _s.replace(_k, "        if SKIP[0] and hl[idx[0]]:\n            continue\n" + _k)
TUBE = tuple(map(float, os.environ.get('FM_TUBE', '0.99,0.87,0.85').split(','))); TUBE_W = float(os.environ.get('FM_TUBE_W', 20)); TUBE_EDGE = os.environ.get('FM_EDGE', '0') == '1'   # the neighborhood of the strands in front of an arc that moves behind
_s = _s.replace(_h, 'ctx.set_source_rgba(*((HALO[0] or (0, 0, 0, 0)) if (HALO[0] is not None and hl[idx[0]]) else (*BG, 1.0))); ctx.set_line_width(halo)')
exec(_s.replace(_a, 'col = PALE if mz[r] < -1.0 else COL[int(hl[idx[0]])]').replace('w = lw + 1.2', 'w = lw + WIDE[0]').replace('col = INK; w = lw', 'col = DIM[0]; w = lw'), _ns)
_s = inspect.getsource(R.fade_unders); _k = "        if len(iu_) < 2 or len(io_) < 2:\n"; assert _s.count(_k) == 1; _s = _s.replace(_k, "        if (min(io, iu), max(io, iu)) in HOOK[0] or SKIP[0] and (hl[iu_].any() or hl[io_].any()):\n            continue\n" + _k); _a, _b = 'hlo = hl[io_].mean() > 0.5', '(PALE if np.mean(z[io_]) < -1.0 else RED)'; assert _s.count(_a) == _s.count(_b) == 1
_c = "        _path(ctx, Q[io_]); ctx.stroke()\n        ctx.restore()"; assert _s.count(_c) == 1
_s = _s.replace(_c, """        if (hl[io_] > 0).all() or not (hl[io_] > 0).any():
            _path(ctx, Q[io_]); ctx.stroke()
        else:                                                      # the end of the arc is near: each part in its own colour, the arc last
            for v_ in ((True, False) if np.mean(z[io_]) < -1.0 else (False, True)):
                w_ = [x_ for x_ in io_ if (hl[x_] > 0) == v_]; ctx.set_source_rgb(*((PALE if np.mean(z[io_]) < -1.0 else COL[1]) if v_ else INK)); ctx.set_line_width(lw + (WIDE[0] if v_ else 0))
                for x_ in w_:
                    ctx.move_to(*Q[x_]); ctx.line_to(*Q[(x_ + 1) % N])
                ctx.stroke()
        ctx.restore()""")
exec(_s.replace(_a, 'hlo = (hl[io_] > 0).mean() > 0.5').replace(_b, '(PALE if np.mean(z[io_]) < -1.0 else COL[max(1, int(np.median(hl[io_])))])').replace('(1.2 if hlo else 0)', '(WIDE[0] if hlo else 0)').replace('if hlo else INK', 'if hlo else DIM[0]'), _ns)


def smooth_curve(P, z, masks, s, step=7.0):
    """more points for drawing: the quadratic B-spline with the points of the curve as control points (it touches every
    segment at its midpoint and stays in the triangles at the corners), with about `step` pixels between two points
    (s: pixels per unit).  Next to a cut the polygon is kept.  The masks belong to the segments.  The diagram does not
    change (checked for a sample of the frames, see the README)."""
    n = len(P); k = int(min(6, math.ceil(float(np.percentile(np.linalg.norm(np.roll(P, -1, 0) - P, axis=1), 90)) * s / step)))
    if k <= 1:
        return P, z, masks
    t = np.arange(k) / k; a = ((1 - t) ** 2 / 2)[None, :, None]; b = ((-2 * t * t + 2 * t + 1) / 2)[None, :, None]; c = (t * t / 2)[None, :, None]
    C = a * np.roll(P, 1, 0)[:, None] + b * P[:, None] + c * np.roll(P, -1, 0)[:, None]     # from one midpoint to the next
    zp, zn = (np.roll(z, 1) + z)[:, None] / 2, (z + np.roll(z, -1))[:, None] / 2; first = (t < 0.5)[None, :]
    Z = np.where(first, zp + (z[:, None] - zp) * (2 * t)[None, :], z[:, None] + (zn - z[:, None]) * (2 * t - 1)[None, :])
    M = [None if m is None else np.where(first, np.roll(m, 1)[:, None], m[:, None]) for m in masks]
    cut = masks[1]
    if cut is None or not cut.any():
        return C.reshape(n * k, 2), Z.reshape(n * k), [None if m is None else m.reshape(n * k) for m in M]
    st = cut | np.roll(cut, 1) | np.roll(cut, -1) | np.roll(cut, 2)       # the ends of a cut segment and their neighbours
    mid = (np.roll(P, 1, 0) + P) / 2; pts, zs, ms = [], [], [[] for _ in masks]
    for i in range(n):
        if st[i]:
            pts += [mid[i], P[i]]; zs += [zp[i, 0], z[i]]
            for q, m in zip(ms, masks):
                if m is not None:
                    q += [m[i - 1], m[i]]
        else:
            pts += list(C[i]); zs += list(Z[i])
            for q, m in zip(ms, M):
                if m is not None:
                    q += list(m[i])
    return np.array(pts), np.array(zs), [None if m is None else np.array(q, m.dtype) for q, m in zip(ms, masks)]


def arrow(ctx, q, v, col, al, L=30.0, W=13.0):
    v = v / max(np.hypot(*v), 1e-12); n = np.array([-v[1], v[0]]); tip, a, m, c = q + v * L * 0.55, q - v * L * 0.45 + n * W, q - v * L * 0.22, q - v * L * 0.45 - n * W
    for grow in (True, False):                                   # a white edge, then the head
        ctx.new_path(); ctx.move_to(*tip); [ctx.line_to(*x) for x in (a, m, c)]; ctx.close_path(); ctx.set_line_join(cairo.LINE_JOIN_ROUND)
        if grow:
            ctx.set_source_rgba(*R.BG, al); ctx.set_line_width(7.0); ctx.stroke()
        else:
            ctx.set_source_rgba(*col, al); ctx.fill()


def goal_(r, ctx, cam):
    """the new place of the arc, dashed"""
    if r.get('goal') is not None and r['tint_a'] > 0.02:          # the new place of the arc
        G = cam.T(r['goal'].astype(float)); ctx.new_path(); ctx.move_to(*G[0]); [ctx.line_to(*g) for g in G[1:]]
        ctx.set_source_rgba(*(SKY if r.get('under') else R.RED), 0.75 * r['tint_a']); ctx.set_line_width(3.0); ctx.set_dash([11, 9]); ctx.set_line_cap(cairo.LINE_CAP_BUTT); ctx.stroke(); ctx.set_dash([])


def draw_body(r, b):
    if not r.get('under'):
        return body_(r, b)
    keep = COL[1], R.RED, R.PALE, _ns['PALE']                     # behind the diagram: blue in the place of red
    COL[1], R.RED, R.PALE, _ns['PALE'] = SKY, SKY, SKY_LOW, SKY_LOW
    try:
        return body_(r, b)
    finally:
        COL[1], R.RED, R.PALE, _ns['PALE'] = keep


def runs_(m):
    """the runs of consecutive marked segments of a closed curve, as lists of points"""
    n = len(m); i0 = int(np.argmin(m)) if not m.all() else 0; out = []; cur = []
    for j in range(n):
        i = (i0 + j) % n
        if m[i]:
            cur = cur or [i]; cur.append((i + 1) % n)
        elif cur:
            out.append(cur); cur = []
    return out + ([cur] if cur else [])


def tubes(ctx, cam, r, b, P, z, hl, cut):
    """an arc moves behind: the other strands get a band in a light color, which covers the arc and the region behind them"""
    a = min(1.0, float(r['tint_a']))
    if r['tint'] is None or a <= 0.01 or hl is None or not hl.any():
        return
    Q = cam.T(P); keep = _ns['BG']; ctx.push_group(); ctx.set_line_join(cairo.LINE_JOIN_ROUND)
    for run in runs_(hl > 0):
        ctx.set_line_cap(cairo.LINE_CAP_ROUND); ctx.set_source_rgb(*SKY); ctx.set_line_width(4.2 + 2.4); R._path(ctx, Q[run]); ctx.stroke()
    ctx.set_line_cap(cairo.LINE_CAP_BUTT)                          # opaque: nothing shows through the band
    for c, w in (((0.93, 0.66, 0.63), TUBE_W + 3.0), (TUBE, TUBE_W))[0 if TUBE_EDGE else 1:]:
        ctx.set_source_rgb(*c); ctx.set_line_width(w)
        for run in runs_(hl == 0):
            R._path(ctx, Q[run])
        ctx.stroke()
    _ns['BG'] = TUBE; SKIP[0] = True
    try:
        _ns['draw_state'](ctx, cam, P, z, hl=hl, cut=cut, halo_extra=float(b.get('halo', 12.0)), shadow=False)
        _ns['fade_unders'](ctx, cam, P, z, hl=hl, cut=cut, gap=GAP * min(1.0, float(b.get('halo', 12.0)) / 12.0))
    finally:
        _ns['BG'] = keep; SKIP[0] = False; ctx.pop_group_to_source()
    ctx.paint_with_alpha(a)


def ends(P, z, masks, s):
    """a few points more next to the two ends of the arc that moves, so that the smoothing does not move the curve there: otherwise
    the first crossing of the arc could come to lie on the strand that continues it"""
    hl = masks[0]; n = len(P); L = np.linalg.norm(np.roll(P, -1, 0) - P, axis=1) * s; add = {}
    for a in np.nonzero(hl != np.roll(hl, 1))[0]:                 # the point a is an end; the segments a - 1 and a meet there
        for i, back in ((a, False), ((a - 1) % n, True)):
            for d in (2.5, 7.0, 14.0):
                if d < 0.6 * L[i]:
                    add.setdefault(i, set()).add(1 - d / L[i] if back else d / L[i])
    if not add:
        return P, z, masks
    I, T = [], []
    for i in range(n):
        for t in [0.0] + sorted(add.get(i, ())):
            I.append(i); T.append(t)
    I = np.array(I); T = np.array(T); J = (I + 1) % n
    return P[I] + T[:, None] * (P[J] - P[I]), z[I] + T * (z[J] - z[I]), [None if m is None else m[I] for m in masks]


def small_loops(P, hl, s, most=60.0):
    """the pairs of segments of the moving arc that cross in a hook shorter than `most` pixels, and whether there is a longer loop"""
    I, _, J, _ = fastgeom.intersections(P); o = hl[I] & hl[J]
    if not o.any():
        return set(), False
    S = np.r_[0, np.cumsum(np.linalg.norm(np.roll(P, -1, 0) - P, axis=1))] * s; d = np.abs(S[J] - S[I]); d = np.minimum(d, S[-1] - d)
    return {(int(a), int(b)) for a, b in zip(I[o & (d < most)], J[o & (d < most)])}, bool((o & (d >= most)).any())


def prepare(r, P, z, masks, s):
    """the curve as it is drawn.  An arc that moves lies in front of (behind) all other strands up to its ends, also where its height is still rising."""
    move = r.get('mode') in ('front', 'behind') and masks[0] is not None and masks[0].dtype == bool and masks[0].any() and not masks[0].all()
    if move:
        P, z, masks = ends(P, z, masks, s)
    P, z, masks = smooth_curve(P, z, masks, s); HOOK[0] = set()
    if move:
        hl = masks[0]; HOOK[0], loop = small_loops(P, hl, s)
        if not loop:                                              # a loop (R1) keeps its own crossing
            m = hl & np.roll(hl, 1); z = z.copy(); z[m] = np.maximum(z[m], 1.1) if r['mode'] == 'front' else np.minimum(z[m], -1.1)
    return P, z, masks


def mend(ctx, cam, P):
    """at a sharp turn the white edge of a strand can cut the same strand a little further on, which looks like a crossing: draw such pieces
    again.  Only pieces far from all crossings, and with no other part of the knot close by."""
    from scipy.spatial import cKDTree
    Q = cam.T(P); N = len(Q); M = (Q + np.roll(Q, -1, 0)) / 2; I, T, _, _ = fastgeom.intersections(P)
    S = np.r_[0, np.cumsum(np.linalg.norm(np.roll(Q, -1, 0) - Q, axis=1))]; tot = S[-1]; t = cKDTree(M)
    far = cKDTree(Q[I] + T[:, None] * (np.roll(Q, -1, 0) - Q)[I]).query(M)[0] > 17 if len(I) else np.ones(N, bool)
    v = np.roll(Q, -1, 0) - Q; v /= np.maximum(np.linalg.norm(v, axis=1), 1e-9)[:, None]
    turn = np.zeros(N, bool)
    for i, j in t.query_pairs(11.0):
        d = abs(S[i] - S[j]); d = min(d, tot - d)
        if d >= 45:
            far[i] = far[j] = False                                # another part of the knot is close: leave the picture as it is
        elif (v[i] * v[j]).sum() < 0.6:
            turn[i] = turn[j] = True
    ok = far & turn
    if ok.any():
        ctx.set_line_cap(cairo.LINE_CAP_ROUND); ctx.set_line_join(cairo.LINE_JOIN_ROUND); ctx.set_source_rgb(*DIM[0]); ctx.set_line_width(4.2)
        for run in runs_(ok):
            R._path(ctx, Q[run]); ctx.stroke()


def body_(r, b):
    cam = R.Camera(); cam.c, cam.s = b['c'], b['s']
    P, z = b['P'].astype(float), b['z'].astype(float); n = len(P)
    hl, cut, glow = (mask(b[k], n) for k in ('hl', 'cut', 'glow'))
    if b.get('hl2') is not None:
        WIDE[0] = 3.0; hl = hl.astype(int) + mask(b['hl2'], n)                  # 2 on the second strand
    P, z, (hl, cut, glow) = prepare(r, P, z, [hl, cut, glow], cam.s)
    d_ = 0.78 * float(b.get('dim', 0.0)); DIM[0] = tuple((1 - d_) * x + d_ * y for x, y in zip(R.INK, R.BG))
    if b.get('hl2') is None:
        WIDE[0] = 1.2
    surf, ctx = R.new_frame()
    ctx.rectangle(0, 0, X0, Y1); ctx.clip()
    if b.get('band') is not None and b['band'][1] > 0.01:        # the faces between the two strands of a double
        ctx.push_group(); ctx.set_source_rgb(*BAND)
        for Q in b['band'][0]:
            T = cam.T(Q.astype(float)); ctx.move_to(*T[0])
            for q in T[1:]:
                ctx.line_to(*q)
            ctx.close_path(); ctx.fill()
        ctx.pop_group_to_source(); ctx.paint_with_alpha(b['band'][1])
    if b.get('face') is not None and b['face'][1] > 0.01:        # the face between the two crossings of a 4-move
        T = cam.T(b['face'][0].astype(float)); ctx.move_to(*T[0])
        for q_ in T[1:]:
            ctx.line_to(*q_)
        ctx.close_path(); ctx.set_source_rgba(0.90, 0.90, 0.88, b['face'][1]); ctx.fill()
    disks = []
    for c, rad, al, up in b.get('marks', ()):                    # the crossings that change: a disk under the strands in the colour of the strand on top
        fill, line = DISK[3 - up if b.get('after') else up]
        q = cam.T(np.array([c]))[0]; pu = float(b.get('pulse', 0.0)); rr = min(max(rad * cam.s, 38.0), 62.0) * (1 + 0.25 * pu); disks.append((q[0], q[1], rr, al, pu, line))
        ctx.new_path(); ctx.set_source_rgba(*fill, al); ctx.arc(q[0], q[1], rr, 0, 2 * np.pi); ctx.fill()
    if b.get('core') is not None and b['core'][2] > 0.01:        # the companion, inside the band
        Q, zq, al = b['core']; ctx.push_group()
        R.draw_state(ctx, cam, Q.astype(float), zq.astype(float), lw=3.0, halo_extra=0.0, shadow=False)
        ctx.pop_group_to_source(); ctx.paint_with_alpha(0.45 * al)
    behind = r.get('under') or b.get('hl2') is not None           # the yellow band lies behind the strands
    HALO[0] = None
    if r.get('under') and r['tint'] is not None:                  # behind the diagram: the region is painted first, and the other strands lie in front of it
        R.tint_polygon(ctx, cam, r['tint'].astype(float), r['tint_a'], SKY_TINT); goal_(r, ctx, cam)
    if behind and glow is not None and glow.any() and r['glow_a'] > 0.01:
        R.glow_path(ctx, cam, P, glow, r['glow_a']); al = min(1.0, r['glow_a']); HALO[0] = (*(x * (1 - al + al * y) for x, y in zip(R.BG, R.GLOW)), 1.0)
    if r.get('under'):
        WIDE[0] = 2.4; HALO[0] = ()                               # this arc lies below all other strands: no white edge
    _ns['draw_state'](ctx, cam, P, z, hl=hl, cut=cut, halo_extra=float(b.get('halo', 12.0)))   # thin doubles: a narrow halo
    _ns['fade_unders'](ctx, cam, P, z, hl=hl, cut=cut, gap=GAP * min(1.0, float(b.get('halo', 12.0)) / 12.0))   # the white gap of the under strand at a crossing
    if r.get('mode') == 'plain' and hl is None and cut is None:
        mend(ctx, cam, P)
    if r.get('mode') == 'front' and hl is not None and hl.dtype == bool and hl.any() and not hl.all() and not small_loops(P, hl, cam.s)[1]:
        Q = cam.T(P); ctx.set_line_join(cairo.LINE_JOIN_ROUND)     # the arc once more on top: the gaps of crossings close to it must not cut it
        for run in runs_(hl):
            ctx.set_line_cap(cairo.LINE_CAP_BUTT); ctx.set_source_rgb(*R.BG); ctx.set_line_width(4.2 + float(b.get('halo', 12.0))); R._path(ctx, Q[run]); ctx.stroke()
            ctx.set_line_cap(cairo.LINE_CAP_ROUND); ctx.set_source_rgb(*COL[1]); ctx.set_line_width(4.2 + WIDE[0]); R._path(ctx, Q[run]); ctx.stroke()
    HALO[0] = None
    if r.get('under'):
        tubes(ctx, cam, r, b, P, z, hl, cut)
    if not behind:
        R.glow_path(ctx, cam, P, glow, r['glow_a'])
    if r['tint'] is not None and not r.get('under'):              # multiplied after the strands, so that their white gaps are tinted, too
        R.tint_polygon(ctx, cam, r['tint'].astype(float), r['tint_a'], (1.0, 0.89, 0.875)); goal_(r, ctx, cam)
    if r.get('outline') is not None:                              # the disk of the 4-move: a dotted line around the twist region
        q_, a = r['outline']
        if a > 0.01:
            q_ = cam.T(q_.astype(float)); ctx.new_path(); ctx.move_to(*q_[0]); [ctx.line_to(*x_) for x_ in q_[1:]]; ctx.close_path(); ctx.set_source_rgba(*R.RED, a); ctx.set_line_width(2.4); ctx.set_dash([8, 6]); ctx.set_line_cap(cairo.LINE_CAP_BUTT); ctx.stroke(); ctx.set_dash([])
    else:
        for c, rad, a in r['rings']:
            R.ring(ctx, cam, c, rad, alpha=a)
    for x, y, rr, al, pu, line in disks:
        ctx.new_path(); ctx.set_source_rgba(*line, al); ctx.set_line_width(4.0 + 2.0 * pu); ctx.arc(x, y, rr, 0, 2 * np.pi); ctx.stroke()
    if b.get('mark') is not None:                                # a place to look at (not the disk of a 4-move)
        c, rad, a = b['mark']; q = cam.T(np.array([c]))[0]; ctx.new_path(); ctx.set_source_rgba(*R.BLUE, a)
        ctx.set_line_width(2.5); ctx.arc(q[0], q[1], rad * cam.s, 0, 2 * np.pi); ctx.stroke()
    for p, d, c, al in b.get('arrows', ()):                      # the direction along the knot
        q = cam.T(np.array([p]))[0]; q2 = cam.T(np.array([[p[0] + d[0] * 1e-3, p[1] + d[1] * 1e-3]]))[0]; arrow(ctx, q, q2 - q, COL[c], al)
    ctx.reset_clip()
    if r['inset'] > 0.02:
        R.inset(ctx, P, z, cam.view_box(), r['inset'], hl=hl)
    return surf


def picture(r):
    a = arr(draw_body(r, r))
    if 'z2' in r:                                                # the over and under strands change
        import cv2
        b2 = dict(r); b2['z'] = r['z2']; b2['after'] = True; a = cv2.addWeighted(a, 1 - r['mix'], arr(draw_body(r, b2)), r['mix'], 0)
    if 'blend' in r:
        import cv2
        b2, t = r['blend']; a = cv2.addWeighted(a, 1 - t, arr(draw_body(r, b2)), t, 0)
    return a


_side, _cap = {}, {}
TEXT = dict(red=('arc moving in front', '手前側を動く弧'), blue=('arc moving behind', '奥側を動く弧'), dash=('where the arc goes', '弧の移る先'),
            tint=('between old and new place', '移動の前と後の間'), glow=('the moving part', '動く所'), tube=('strands in front of the arc', '弧より手前の紐'), cross=('crossing: under strand fades', '交点：下の線は薄くなる'),
            pair=('the two strands of the 4-move', 'ひねる 2 本の紐'), disk=('color of the strand on top', '上を通る紐の色'), arrow=('direction along the knot', '結び目に沿った向き'),
            ring=('disk of the 4-move', '4-move を行う円板'))
ROWS = dict(front=('red', 'dash', 'tint', 'glow', 'cross'), behind=('blue', 'dash', 'tint', 'glow', 'tube', 'cross'), swap=('pair', 'disk', 'arrow'), explain=('pair', 'disk', 'arrow'),
            twist=('pair', 'ring', 'arrow', 'glow'), plain=('cross',))
KIND = [r['typ'] for r in sorted(pickle.load(open('rows16.pkl', 'rb')), key=lambda r: r['i'])]
KCOL = {'par': (0.05, 0.45, 0.42), 'anti': (0.47, 0.22, 0.62)}


def side(l, key):
    """the layer to the right of the picture: line, legend of this scene, and how far we are"""
    if (l, key) not in _side:
        mode, done, now = key; surf, ctx = R.new_frame()
        ctx.set_source_rgb(0.85, 0.86, 0.84); ctx.rectangle(X0, 40, 1.5, R.H - R.CAP - 70); ctx.fill()
        ctx.select_font_face(R.FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL); x = R.W - 440; col = SKY if mode == 'behind' else R.RED; tint = SKY_TINT if mode == 'behind' else (1.0, 0.86, 0.84)
        def line(y, c, w=5.4, dash=None, x0=x + 4, x1=x + 58):
            ctx.new_path(); ctx.set_source_rgb(*c); ctx.set_line_width(w); ctx.set_line_cap(cairo.LINE_CAP_BUTT if dash else cairo.LINE_CAP_ROUND); ctx.set_dash(dash or []); ctx.move_to(x0, y); ctx.line_to(x1, y); ctx.stroke(); ctx.set_dash([])
        for i, kind in enumerate(ROWS[mode]):
            y = 414 + 54 * i
            if kind in ('red', 'blue'):
                line(y, col)
            elif kind == 'dash':
                line(y, col, 3.0, [11, 9])
            elif kind == 'tint':
                ctx.set_source_rgb(*tint); ctx.rectangle(x + 4, y - 14, 54, 28); ctx.fill()
            elif kind == 'glow':
                line(y, R.GLOW, 22, None, x + 12, x + 50); line(y, col)
            elif kind == 'tube':
                line(y, (0.93, 0.66, 0.63), TUBE_W + 3 * TUBE_EDGE, [100], x + 4, x + 58) if TUBE_EDGE else None; line(y, TUBE, TUBE_W, [100], x + 4, x + 58); line(y, R.INK, 4.2, [100])
            elif kind == 'pair':
                line(y - 6, R.RED); line(y + 6, COL[2])
            elif kind == 'disk':
                for c, dx in ((1, 17), (2, 45)):
                    f, e = DISK[c]; ctx.new_path(); ctx.arc(x + dx, y, 12, 0, 2 * np.pi); ctx.set_source_rgb(*f); ctx.fill_preserve(); ctx.set_source_rgb(*e); ctx.set_line_width(2.5); ctx.stroke()
            elif kind == 'arrow':
                line(y, R.RED); arrow(ctx, np.array([x + 31.0, y]), np.array([1.0, 0.0]), R.RED, 1.0)
            elif kind == 'ring':
                ctx.new_path(); ctx.set_source_rgb(*R.RED); ctx.set_line_width(2.0); ctx.set_dash([8, 6]); ctx.arc(x + 31, y, 15, 0, 2 * np.pi); ctx.stroke(); ctx.set_dash([])
            elif kind == 'cross':
                cx = x + 31; g = cairo.LinearGradient(cx, y - 18, cx, y + 18)
                for o, c in ((0.0, R.INK), (0.32, (0.62, 0.63, 0.63)), (0.68, (0.62, 0.63, 0.63)), (1.0, R.INK)):
                    g.add_color_stop_rgb(o, *c)
                ctx.set_source(g); ctx.set_line_width(4.2); ctx.set_line_cap(cairo.LINE_CAP_BUTT); ctx.move_to(cx, y - 18); ctx.line_to(cx, y - 8.5); ctx.move_to(cx, y + 8.5); ctx.line_to(cx, y + 18); ctx.stroke(); line(y, R.INK, 4.2)
            ctx.set_source_rgb(*R.MUTED); ctx.set_font_size(24); ctx.move_to(x + 76, y + 9); ctx.show_text(TEXT[kind][l])
        y = 868; ctx.set_font_size(21)                             # the 16 moves
        for i, t in enumerate(KIND if done >= 0 else (), 1):
            c = KCOL[t]; w = 22.0; q = x + 4 + (i - 1) * 25.0; ctx.new_path(); ctx.rectangle(q, y, w, 24)
            if i < done or (i == done and not now):
                ctx.set_source_rgb(*c); ctx.fill()
            elif i == done:
                ctx.set_source_rgb(*c); ctx.fill(); ctx.new_path(); ctx.rectangle(q - 4, y - 4, w + 8, 32); ctx.set_line_width(2.5); ctx.set_source_rgb(*R.INK); ctx.stroke()
            else:
                ctx.set_source_rgb(*(0.8 * b + 0.2 * a for a, b in zip(c, R.BG))); ctx.fill()
        for dx, t, s_ in ((4, 'par', ('parallel', '平行')), (150, 'anti', ('antiparallel', '反平行'))) if done >= 0 else ():
            ctx.set_source_rgb(*KCOL[t]); ctx.rectangle(x + dx, y - 38, 16, 16); ctx.fill(); ctx.set_source_rgb(*R.MUTED); ctx.move_to(x + dx + 24, y - 23); ctx.show_text(s_[l])
        _side[(l, key)] = arr(surf).copy()
    return _side[(l, key)]


def cap(meta, l):
    key = (l, repr(meta))
    if key not in _cap:
        title, sub, right, badge = meta
        surf, ctx = R.new_frame()
        R.caption(ctx, title[l], sub[l], right[l], None if badge is None else (badge[0][l], badge[1]))
        if len(_cap) > 40:
            _cap.clear()
        _cap[key] = arr(surf)[Y1:].copy()
    return _cap[key]


def compose(body, r, l):
    out = body.copy(); s = side(l, (r['mode'], r['done'], r['now']))
    if r['inset'] > 0.02:
        out[:, X0:X0 + 4] = s[:, X0:X0 + 4]; out[372:Y1, X0:] = s[372:Y1, X0:]
    else:
        out[:Y1, X0:] = s[:Y1, X0:]
    out[Y1:] = cap(r['meta'], l)
    return out


def encoder(path):
    return subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'bgr0', '-s', f'{R.W}x{R.H}', '-r', '30', '-i', '-',
                             '-vf', 'scale=out_color_matrix=bt709:out_range=tv,format=yuv420p', '-c:v', 'libx264', '-preset', 'medium', '-tune', 'animation',
                             '-crf', '23', '-threads', '1', '-colorspace', 'bt709', '-color_primaries', 'bt709', '-color_trc', 'bt709', '-f', 'mp4', path],
                            stdin=subprocess.PIPE)


def load(work, k):
    return pickle.load(open(f'{work}/part_{k:02d}.pkl', 'rb'))


def render(work, k):
    outs = [f'{work}/{l}_{k:02d}.mp4' for l in LANG]
    if all(map(os.path.exists, outs)):
        return
    rec = load(work, k)
    enc = [encoder(o + '.tmp') for o in outs]
    last = body = None
    for r in rec:
        body = picture(r)
        for l, e in enumerate(enc):
            e.stdin.write(compose(body, r, l).tobytes())
    for e, o in zip(enc, outs):
        e.stdin.close(); assert e.wait() == 0
        os.replace(o + '.tmp', o)
    print('part', k, len(rec), 'frames', flush=True)


if __name__ == '__main__':
    work, args = sys.argv[1], sys.argv[2:]
    if args and args[0] == '--still':
        rec = load(work, int(args[1])); r = rec[int(args[2])]
        a = compose(picture(r), r, LANG.index(args[4]) if len(args) > 4 else 0)
        import cv2; cv2.imwrite(args[3], a[:, :, :3])
    elif args and args[0] == '--join':
        for l in LANG:
            fs = sorted(glob.glob(f'{work}/{l}_[0-9][0-9].mp4')); assert len(fs) == 18, len(fs)
            open(f'{work}/{l}.txt', 'w').write(''.join(f"file '{os.path.abspath(f)}'\n" for f in fs))
            subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0', '-i', f'{work}/{l}.txt', '-c', 'copy',
                            '-movflags', '+faststart', f'{work}/fig8_cable_unknotting_{l}.mp4'], check=True)
    else:
        for k in map(int, args) if args else range(18):
            render(work, k)
