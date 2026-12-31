"""The animation of the sequence of 16 four-moves, part 1: the motion.

    python3 build_chain21.py            # chain16.pkl
    python3 anim21.py WORKDIR [PART..]  # WORKDIR/part_00.pkl (introduction), part_01..21 (the moves), part_22 (the end); resumable

Differences from anim_explicit.py: an arc that is over (or under) at all its crossings moves in one motion, and a 4-move
is shown on the twist region itself: the two strands are cut at one side of the dotted circle, twisted by two full turns,
and joined again, so that k half twists become k - 4 half twists (do_twist)."""
import sys, os, math, pickle, time
import numpy as np
import fastgeom
import anim_explicit as X
from anim_explicit import A, Recorder, ease, both, RED, BLUE
from geom import extract, zprofile, cumlen, refine
from move import sub_polyline, resample_open
from record import isomorphism
from scipy.spatial import cKDTree
from relax2 import relax2
from quality import fmt

N21 = 16
X.KIND.update({
    'PU-over': (('move an arc that lies on top', 'The red arc is over at all its crossings, so it can slide above the rest of the diagram to its new place.'),
                ('一番上の弧を動かす', '赤い弧は，通るすべての交点で上を通る．図式の上をすべらせて，新しい場所へ移してよい')),
    'PU-under': (('move an arc that lies at the bottom', 'The red arc is under at all its crossings, so it can slide below the rest of the diagram to its new place.'),
                 ('一番下の弧を動かす', '赤い弧は，通るすべての交点で下を通る．図式の下をすべらせて，新しい場所へ移してよい'))})
SP = A.SP
unit = A.unit
perp = lambda v: np.array([-v[1], v[0]])
smooth01 = lambda x: (lambda t: t * t * t * (10 - 15 * t + 6 * t * t))(np.clip(x, 0, 1))


from ribbon import strands, region, make, shape, pull_in
from matplotlib.path import Path
X.KIND['SWING'] = (('move the outer arc to the other side', 'The red arc lies on the outside. It slides above the whole diagram to the other side, so that the next twist region is visible.'),
                   ('外側の弧を反対側へ回す', '赤い弧は一番外側にある．図式全体の上をすべらせて反対側へ移すと，次にひねる 2 本が隣どうしに並ぶ'))
_pe = A.plan_elem


def plan_swing(P, z, B, Aft, kind, hl):
    """plan_elem for the move SWING: the edge hl = (first crossing, second crossing, 'A' or 'B') of a bigon that is the outer
    face goes around the other side of the diagram; the diagram on the sphere does not change"""
    if kind != 'SWING':
        return _pe(P, z, B, Aft, kind, hl)
    ex, ra, rb, par = strands(P, z, B, hl[0]); ps = ex['passes']; m = len(ps); S = cumlen(P)[0]; total = S[-1]; i = hl[1]
    r = ra if hl[2] == 'A' else rb; a, b = (r[i], r[i + 1]) if (r[i + 1] - r[i]) % m == 1 else (r[i + 1], r[i])
    s0, s1 = ps[a][0], ps[b][0]; ln = (s1 - s0) % total; e = min(0.12 * ln, 3 * SP)
    old, oi = sub_polyline(P, S, total, s0 + e, s1 - e); rest, ri = sub_polyline(P, S, total, (s1 - e) % total, (s0 + e) % total)
    pl = dict(typ='over', old_arc=old, arc_idx=oi, rest=rest, rest_idx=ri, gates=[], rest_cross=list(range(ex['n'])))
    Xr = list(A.crossing_points(P, ex, set(range(ex['n']))).values()); zrest, zold = A.rest_heights(pl, z), A.arc_heights(pl, z)
    c = P.mean(0); m_ = old[len(old) // 3: len(old) - len(old) // 3]; q = m_[np.argmax(np.linalg.norm(m_ - c, axis=1))]; far = q + unit(q - c) * 60 * SP
    mid_ = np.arange(len(old))[len(old) // 5: len(old) - len(old) // 5]; dd, jj = cKDTree(rest[4:-4]).query(old[mid_]); i1 = int(mid_[np.argmin(dd)]); w = rest[4 + jj[np.argmin(dd)]]
    i0 = int(np.argmin(np.linalg.norm(old - q, axis=1))); path_ = old[min(i0, i1):max(i0, i1) + 1]
    bar = np.vstack([resample_open(np.array([w, old[i1]]), 40), path_ if i1 <= i0 else path_[::-1], resample_open(np.array([q, far]), 80)])
    for div in (3.0, 4.0):
        ras = A.Raster(P, SP, div=div, dil=1)
        class R2:                                               # a line from the diagram across the old arc to infinity is an obstacle too
            def __getattr__(self, k):
                return getattr(ras, k)

            def obstacles(self, l):
                return ras.obstacles(list(l) + [bar])
        rt = A.route_through2(R2(), rest, old[0], unit(old[1] - old[0]), [], old[-1], unit(old[-1] - old[-2]), Xr, SP)
        if rt is None:
            continue
        Rr = A.relax_route(A.chaikin(rt, 2), [], rest, Xr, SP)
        if Rr is None:
            Rr = A.relax_route(rt, [], rest, Xr, SP)
        if Rr is None:
            continue
        P2 = np.vstack([Rr[:-1], rest[:-1]]); z2 = np.r_[A.lifted_heights(len(Rr), 0, None, 'over')[:-1], zrest[:-1]]; exn = extract(P2, z2)
        if not A.iso_ex(exn, B):
            continue
        zc = zprofile(P2, exn['passes'], exn['total']); return dict(plan=pl, old=old, rest=rest, zrest=zrest, zold=zold, route=Rr, newP=P2,
                    newz=z2, zclean=zc, q=A.quality(P2, zc, SP, ex=exn, near=Rr), div=div, gates=[])
    return None


A.plan_elem = plan_swing


def outer_bigon(P, z, B, tw):
    """if a face with two edges between two crossings of the twist region is the outer face: (i, the shorter of its edges)"""
    ex, ra, rb, par = strands(P, z, B, tw); ps = ex['passes']; m = len(ps); S = cumlen(P)[0]; total = S[-1]
    def edge(r, i):
        f = (r[i + 1] - r[i]) % m == 1; a, b = (r[i], r[i + 1]) if f else (r[i + 1], r[i])
        Q = sub_polyline(P, S, total, ps[a][0], ps[b][0])[0]; return (Q if f else Q[::-1]), ps[a][0], ps[b][0]
    for i in range(len(tw) - 1):
        (a, a0, a1), (b, b0, b1) = edge(ra, i), edge(rb, i); s_ = S[:-1]; e = 1.5 * SP
        pts = P[((s_ - a0 + e) % total > (a1 - a0) % total + 2 * e) & ((s_ - b0 + e) % total > (b1 - b0) % total + 2 * e)]      # the rest of the curve
        if len(pts) and Path(np.vstack([a, b[::-1]])).contains_points(pts).mean() > 0.5:
            L = lambda x: np.linalg.norm(np.diff(x, axis=0), axis=1).sum()
            return i, 'A' if L(a) <= L(b) else 'B'
    return None


FULL = set(map(int, filter(None, os.environ.get('FULL', '').split(','))))     # moves with k = 2 that are shown with the twisting band
SUB = (('Cut the red and the blue strand at one side of the dotted circle, turn that end by two full turns (four half twists), and reconnect.',
        '赤と青の 2 本を点線の円の片側で切り，その端を 2 回転（半ひねり 4 個分）させて，つなぎ直す'))


def do_twist(mv, P, z, B, tw, k, Dp, tag):
    sub = mv.sub; mv.sub = ('First bring the red arc close to the strand that it crosses twice (an isotopy of the plane).', 'まず，2 回交わっている 2 本の間を縮めて，並べる（平面上の変形）')
    st, P2, z2 = pull_in(P, z, B, tw); L = np.cumsum([0.0] + [max(0.0, y[3] - x[3]) for x, y in zip(st, st[1:])])
    if st:
        Q = np.vstack([x[0][x[2]] for x in (st[0], st[-1])]); lo, hi = Q.min(0), Q.max(0); c = (lo + hi) / 2; half = max((hi - lo).max() * 0.75, 14 * SP); focus = (c - half, c + half)
        focus = None if mv.zoom_gain(P, focus) < 1.25 else A.cap_zoom(mv, P, focus, 2.6); fwm = 1.0 if focus is not None else 0.0
        for j in range(16):
            mv.frame(st[0][0], st[0][1], hl=st[0][2], focus=focus, fw=fwm * ease((j + 1) / 16), glow=st[0][2], glow_a=0.8 * math.sin(math.pi * (j + 1) / 17))
        n = int(np.clip(L[-1] / SP * 1.5, 14, 60))
        for j in range(n):
            x = L[-1] * ease((j + 1) / n); i = min(int(np.searchsorted(L, x, 'right')) - 1, len(st) - 2); f = (x - L[i]) / max(L[i + 1] - L[i], 1e-12); a_, b_ = st[i], st[i + 1]
            if len(a_[0]) != len(b_[0]) or np.abs(a_[0] - b_[0]).max() > 12 * SP:
                f, b_ = 0.0, a_
            mv.frame((1 - f) * a_[0] + f * b_[0], a_[1], hl=a_[2], focus=focus, fw=fwm)
        P, z = P2, z2
    mv.sub = sub
    g = region(P, z, B, tw); r0 = g['R']; good = g['R'] >= 4.2 * SP and shape(g, B[0]) and g['rough'] < 4; t = 0
    while not good and t < 6:                                   # make room around the twist region
        t += 1; P, z = A.show_relax(mv, P, z, steps_=60, frames=14, balloons=[(g['c'], 9 * SP, 3.0)], rep=3.5, xlong=6.0, title='動かす前に場所を空ける（平面上の変形）')
        g = region(P, z, B, tw); good = g['R'] >= (4.2 if t < 3 else 3.0) * SP and shape(g, B[0]) and g['rough'] < (4 if t < 3 else 9)
    A.say(f'  {tag}: disk of radius {r0 / SP:.1f} -> {g["R"] / SP:.1f} SP, band {g["rel"]}, {g["straight"]}, {g["win"]}, rounds {t}, roughness {g.get("rough", 9):.2f}')
    if not good:
        pickle.dump((P, z, B, tw, k, Dp), open('/tmp/bad.pkl', 'wb'))
    assert good, 'no room for the band'
    c, rad = g['c'], 1.12 * g['R']; ring = lambda a: ((c, rad, a),); half = max(3.0 * rad, 14 * SP); focus = (c - half, c + half)
    if mv.zoom_gain(P, focus) < 1.25:
        focus = None
    else:
        focus = A.cap_zoom(mv, P, focus, 2.6)
    fwm = 1.0 if focus is not None else 0.0
    def fr(*q, **kw):                                           # a frame with the strand B in blue
        n = len(mv.rec); mv.frame(*q, **kw)
        for rec in mv.rec[n:]:
            rec['hl2'] = np.packbits(g['second'])
    Q, zq, hl, cut = make(g, 0.0, 0.0); n0 = len(extract(Q, zq)['passes']) // 2; assert n0 == B[0], (n0, B[0])
    near = np.linalg.norm(Q - c, axis=1) < 1.3 * rad
    for j in range(24):                                         # where it happens
        a = 0.8 * math.sin(math.pi * min(1.0, (j + 1) / 20)) ** 0.7 if j < 20 else 0.0
        fr(Q, zq, hl=hl, focus=focus, fw=fwm * ease((j + 1) / 16), glow=hl, glow_a=a, rings=ring(ease((j - 4) / 10)))
    for j in range(30):                                         # the twist region becomes a straight band
        Q, zq, hl, cut = make(g, ease((j + 1) / 30), 0.0); fr(Q, zq, hl=hl, focus=focus, fw=fwm, rings=ring(1.0))
    [fr(Q, zq, hl=hl, focus=focus, fw=fwm, rings=ring(1.0)) for _ in range(6)]
    for j in range(96):                                        # two full turns of the end
        Q, zq, hl, cut = make(g, 1.0, ease((j + 1) / 96)); fr(Q, zq, hl=hl, cut=cut, focus=focus, fw=fwm, rings=ring(1.0))
    [fr(Q, zq, hl=hl, focus=focus, fw=fwm, rings=ring(1.0)) for _ in range(16)]
    if k == 2:                                                  # the same places as before the move, all crossings of the region changed
        for j in range(26):
            Q, zq, hl, cut = make(g, 1 - ease((j + 1) / 26), 1.0); fr(Q, zq, hl=hl, focus=focus, fw=fwm, rings=ring(1.0))
    for j in range(14):
        fr(Q, zq, hl=hl, focus=focus, fw=fwm, rings=ring(1 - ease((j + 1) / 14)))
    ex = extract(Q, zq); zn = zprofile(Q, ex['passes'], ex['total']); assert A.iso_ok(Q, zn, Dp), 'not the diagram after the move'
    rr = refine(Q, extract(Q, zn), SP)
    if rr is not None and A.iso_ok(rr[0], rr[1], Dp):
        Q, zn = rr[0], rr[1]
    return Q, zn, focus, fwm


SWAP = ('The color of a disk is the color of the strand on top. At both crossings, the strand on top changes at the same time.',
        '丸の色は，上を通る紐の色．2 つの交点で同時に，上下が入れ替わる')


def do_swap(mv, P, z, B, tw, Dp, tag):
    """a 4-move on two half twists, without moving any strand: the picture stays, and both crossings are changed"""
    ex, ra, rb, par = strands(P, z, B, tw); ps = ex['passes']; m = len(ps); S = cumlen(P)[0]; total = S[-1]; N = len(P); xs = [ps[q][1] for q in ra]
    pts = A.crossing_points(P, ex, set(xs)); c = [np.asarray(pts[x], float) for x in xs]
    up = [1 if ps[q][2] == 'over' else 2 for q in ra]             # the strand on top before the move: 1 (red, ra) or 2 (blue, rb)
    flip = {'over': 'under', 'under': 'over'}; z2 = zprofile(P, [(p[0], p[1], flip[p[2]] if p[1] in xs else p[2]) + tuple(p[3:]) for p in ps], total); assert A.iso_ok(P, z2, Dp), 'not the diagram after the move'
    hl = np.zeros(N, bool); h2 = np.zeros(N, bool); poly = []                             # the two edges between the two crossings, and the face between them
    for r in (ra, rb):
        f = (r[1] - r[0]) % m == 1; a, b = (r[0], r[1]) if f else (r[1], r[0]); s0, s1 = ps[a][0], ps[b][0]; e = 2.4 * SP
        w = (S[:-1] - s0 + e) % total <= (s1 - s0) % total + 2 * e; hl |= w; h2 |= w & (r is rb); Q = sub_polyline(P, S, total, s0, s1)[0]; poly.append(Q if f else Q[::-1])
    face = np.vstack([poly[0], poly[1][::-1]]); lo, hi = P[hl].min(0), P[hl].max(0); mid = (lo + hi) / 2; half = max((hi - lo).max() * 0.7, 11 * SP); focus = (mid - half, mid + half)
    focus = None if mv.zoom_gain(P, focus) < 1.25 else A.cap_zoom(mv, P, focus, 3.0); fwm = 1.0 if focus is not None else 0.0
    def show(n, a0, a1, mix=None, pulse=None):
        for j in range(n):
            t = ease((j + 1) / n); al = a0 + (a1 - a0) * t; q = len(mv.rec); y = 1.0 if mix == 1 else 0.0
            mv.frame(P, z2 if y else z, hl=hl, focus=focus, fw=fwm)
            for rec in mv.rec[q:]:
                rec['face'] = (face.astype(np.float32), float(al)); rec['marks'] = [(x, 1.7 * SP, float(al), u) for x, u in zip(c, up)]; rec['dim'] = float(al); rec['after'] = mix == 1; rec['hl2'] = np.packbits(h2); rec['pulse'] = pulse(j) if pulse else 0.0
                if mix == 't':
                    rec['z2'] = z2.astype(np.float32); rec['mix'] = float(t)
    show(20, 0.0, 1.0); show(28, 1.0, 1.0); show(8, 1.0, 1.0, pulse=lambda j: ease((j + 1) / 8)); show(10, 1.0, 1.0, 't', pulse=lambda j: 1.0)
    show(12, 1.0, 1.0, 1, pulse=lambda j: 1 - ease((j + 1) / 12)); show(32, 1.0, 1.0, 1); show(12, 1.0, 0.0, 1)
    return P, z2, focus, fwm


HALF = {3: ('three half twists', '半ひねり 3 個', 'one half twist of the other sign', '逆向きの半ひねり 1 個'),
        2: ('two half twists', '半ひねり 2 個', 'two half twists of the other sign', '逆向きの半ひねり 2 個'),
        4: ('four half twists', '半ひねり 4 個', 'no twist', 'ひねりなし')}


def step(mv, P, z, C, i):
    st = C['steps'][i - 1]; B, tw, k = st['twist']; Dp = st['end']
    if st['arcs']:
        P, z = X.reidemeister(mv, P, z, st['arcs'], B, (f'Before move {i}', f'第 {i} 手の前'), ('', ''))
    assert A.iso_ok(P, z, B)
    o = outer_bigon(P, z, B, tw)
    if o:
        A.say(f'  {i}: the outer face is a face of the twist region')
        P, z = X.reidemeister(mv, P, z, [(B, 'SWING', (tw,) + o)], B, (f'Before move {i}', f'第 {i} 手の前'), ('', '')); assert outer_bigon(P, z, B, tw) is None
    h = HALF[k]; mv.rate = 1.0
    mv.title = (f'Move {i}  ·  4-move: {h[0]} → {h[2]}', f'第 {i} 手　4-move：{h[1]} → {h[3]}'); mv.badge = (('4-move', '4-move'), RED); mv.sub = SUB
    cr = f'{B[0]} → {Dp[0]}' if B[0] != Dp[0] else f'{B[0]}'
    mv.right = (f'{i} of {N21}      crossings {cr}', f'{i} / {N21}　　交点 {cr}')
    if k == 2 and i not in FULL:
        mv.sub = SWAP; P, z, focus, fwm = do_swap(mv, P, z, B, tw, Dp, f'{i}.0'); assert A.iso_ok(P, z, Dp)
        A.say(f'  {i}.0 4-move done (two crossings changed)'); return P, z
    P, z, focus, fwm = do_twist(mv, P, z, B, tw, k, Dp, f'{i}.0')
    P, z, q = A.tidy(mv, P, z, Dp[0], 60 if k == 2 else 120, 16 if k == 2 else 30, focus, fwm)
    A.say(f'  {i}.0 4-move done: {fmt(q)}'); assert A.iso_ok(P, z, Dp)
    return P, z


import inspect
_i = inspect.getsource(X.intro); _s = ("Now 27 four-moves follow, with Reidemeister moves between them.", "ここから 27 回の 4-move と，その間の Reidemeister 移動が続く")
assert all(_i.count(s) == 1 for s in _s); _ns = dict(vars(X))
exec(_i.replace(_s[0], 'Now 16 four-moves follow, with isotopies between them.').replace(_s[1], 'ここから 16 回の 4-move と，その間の変形（紐の移動）が続く'), _ns)


def finish(mv, P, z):
    """the last curve has no crossing; it becomes round by the curve shortening flow (no crossing appears), rescaled to a fixed area"""
    mv.title = ('The trivial knot', '自明な結び目'); mv.badge = None; mv.right = ('crossings 0', '交点 0')
    mv.sub = ('After 16 four-moves, the 2-cable of the figure-eight knot has become the trivial knot.', '16 回の 4-move で，8 の字結び目の 2-ケーブルは自明な結び目になった')
    area = lambda q: 0.5 * np.sum(q[:, 0] * np.roll(q[:, 1], -1) - np.roll(q[:, 0], -1) * q[:, 1]); N = 300; close = lambda q: np.vstack([q, q[:1]])
    q = resample_open(close(P), N + 1)[:-1]; A0 = abs(area(q)); c0 = q.mean(0); st = [q]; dist = [0.0]
    for _ in range(4000):
        h = np.linalg.norm(np.roll(q, -1, 0) - q, axis=1).mean()
        for _ in range(6):
            q = q + 0.24 * (np.roll(q, -1, 0) + np.roll(q, 1, 0) - 2 * q)
        q = resample_open(close(q), N + 1)[:-1]; q = (q - q.mean(0)) * math.sqrt(A0 / abs(area(q))) + c0
        d = np.linalg.norm(q - st[-1], axis=1).max()
        if d > 0.3 * SP:
            assert len(fastgeom.intersections(q)[0]) == 0; dist.append(dist[-1] + d); st.append(q)
        e = np.roll(q, -1, 0) - q; t = e[:, 0] * np.roll(e[:, 1], -1) - e[:, 1] * np.roll(e[:, 0], -1)
        if (t > 0).all() or (t < 0).all():                      # convex: from here straight to the circle
            break
    else:
        raise RuntimeError('not convex')
    w = q - q.mean(0); ph = np.unwrap(np.arctan2(w[:, 1], w[:, 0])); circ = q.mean(0) + math.sqrt(A0 / math.pi) * np.stack([np.cos(ph), np.sin(ph)], 1)
    for f in np.linspace(0, 1, 21):
        x = (1 - f) * q + f * circ; assert len(fastgeom.intersections(x)[0]) == 0; dist.append(dist[-1] + max(np.linalg.norm(x - st[-1], axis=1).max(), 1e-9)); st.append(x)
    q = circ; D = np.array(dist)
    for j in range(80):
        x = D[-1] * ease((j + 1) / 80); i = min(int(np.searchsorted(D, x, 'right')) - 1, len(st) - 2); f = (x - D[i]) / (D[i + 1] - D[i]); mv.frame((1 - f) * st[i] + f * st[i + 1], np.zeros(N))
    mv.hold(q, np.zeros(N), 90)
    return q, np.zeros(N)


def last(mv, P, z, C):
    P, z = X.reidemeister(mv, P, z, C['last'], C['end'], ('After move 16', '第 16 手の後'), ('', ''))
    return finish(mv, P, z)


def main():
    out = sys.argv[1]; os.makedirs(out, exist_ok=True); end = int(sys.argv[2]) if len(sys.argv) > 2 else N21 + 1
    C = pickle.load(open('chain16.pkl', 'rb')); D1 = pickle.load(open('explicit_frames.pkl', 'rb'))['steps'][0]['frames'][0][0]   # the picture of D_1 of the paper
    A.LOGF = open(f'{out}/motion.log', 'a'); mv = Recorder(); mv.jumps = 0; P = z = None
    X.RATE.update({'PU-over': 0.75, 'PU-under': 0.75, 'SWING': 0.75})
    for k in range(end + 1):
        fn, sn = f'{out}/part_{k:02d}.pkl', f'{out}/state_{k:02d}.pkl'
        if os.path.exists(sn):
            P, z, c, s, mv.jumps = pickle.load(open(sn, 'rb')); mv.cam = A.R.Camera(); mv.cam.c, mv.cam.s = c, s; continue
        t0 = time.time(); mv.rec = []; mv.acc = 0.0; mv.rate = 1.0
        if k == 0:
            P, z = _ns['intro'](mv, dict(steps=[dict(frames=[(D1,)])], intro=dict(end=D1)))
        else:
            P, z = step(mv, P, z, C, k) if k <= N21 else last(mv, P, z, C)
        pickle.dump(mv.rec, open(fn + '.tmp', 'wb'), protocol=5); os.replace(fn + '.tmp', fn)
        pickle.dump((P, z, mv.cam.c, mv.cam.s, mv.jumps), open(sn, 'wb'))
        A.say(f'part {k} done: {len(mv.rec)} frames, new layouts {mv.jumps}, {time.time() - t0:.0f} s')


if __name__ == '__main__':
    main()
