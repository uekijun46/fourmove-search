"""Pace and camera of the animation of the explicit moves.

    python3 pace.py WORKDIR OUTDIR [1]  # reads WORKDIR/part_NN.pkl (after embed_arcs.py), writes OUTDIR/part_NN.pkl

The curves of the frames are not changed, except that frames are added between two frames.  Four things are done.

1. Speed.  In a Reidemeister move the lifted arc used to move from its old place to its new place in a fixed number of
   frames, however far it had to go.  Now the number of frames is chosen so that no point of the arc moves by more than
   VMAX pixels per frame.  The arc moves along the same path as before (embed_arcs.path, so every frame is a simple arc).
   In the other moves (middle arc of a triangle, bringing two arcs together before a 4-move), frames are added by linear
   interpolation where a point moves by more than VMAX pixels.
2. Camera.  The view of each frame is computed again from the frames themselves: it contains the region in which
   something happens (the highlighted arc, the tinted region between the old and the new place, the disk of a 4-move and
   the arcs that move towards it) during the whole move, and it changes slowly (a Gaussian filter in time).  How far the
   camera zooms in is taken from the camera of the input (main() computes the view twice, before and after the frames
   are added; the second time, the input is the result of the first time).
3. Overview.  The small picture of the whole diagram is shown exactly while a part of the diagram is outside the view
   (it fades in before and fades out after).
4. The whole animation is then made 1.5 times faster, in equal steps of time: two frames out of three, every second
   one in the middle between two frames (retime).  The speeds of 1 are those before this step.  With the argument 1
   this step is left out.
"""
import sys, os, glob, pickle, math
import numpy as np
from scipy.ndimage import gaussian_filter1d, maximum_filter1d, minimum_filter1d
from scipy.spatial import cKDTree
import fastgeom
import render2 as R
import embed_arcs as E

VMAX = 14.0            # pixels per frame (30 frames per second)
SIGMA = 9.0            # frames; a change of the view takes about 4 SIGMA frames
RING = 170.0           # radius in pixels of the disk of a 4-move, if the view may come so close
PAD = 70.0             # pixels around the region in which something happens
ZOOM = 0.035           # largest change of the logarithm of the scale per frame
ease = lambda x: (lambda t: t * t * (3 - 2 * t))(min(max(x, 0.0), 1.0))
key = lambda r: (r['meta'][0][0], r['meta'][2][0])
mask = lambda b, n: None if b is None else np.unpackbits(b, count=n).astype(bool)
CAM = R.Camera()
X0, Y0, X1, Y1 = CAM.area


def copy(r, P=None, z=None):
    q = dict(r)
    if P is not None:
        q['P'] = P.astype(np.float32)
    if z is not None:
        q['z'] = z.astype(np.float32)
    return q


# ---------------------------------------------------------------- 1. speed
def flow(c, ratio=1.07, n=260):
    """as embed_arcs.flow (states of the curve shortening flow of the arc c, all simple), with more states"""
    M = len(c); out = [c]; q = E.resample_open(c, max(M, 160)); t, T = 0.0, 1e-5; chord = np.linalg.norm(c[-1] - c[0])
    for _ in range(n):
        while t < T:
            d = np.linalg.norm(np.diff(q, axis=0), axis=1); h = d.mean(); dt = min(T - t, 0.5 * h * h * 20); a = dt / h ** 2; k = len(q) - 2
            ab = np.zeros((2, k)); ab[1] = 1 + 2 * a; ab[0, 1:] = -a; b = q[1:-1].copy(); b[0] += a * q[0]; b[-1] += a * q[-1]
            p = q.copy(); p[1:-1] = E.solveh_banded(ab, b); q = E.resample_open(p, len(q)); t += dt
        if not E.simple(q):
            return out
        out.append(E.resample_open(q, M))
        if np.linalg.norm(np.diff(q, axis=0), axis=1).sum() < 1.002 * chord:
            break
        T *= ratio
    return out


def flow_c(c, rho=1.4, n=150, ratio=1.09):
    """states of the arc c while it is pulled tight with both ends clamped: the first two and the last two points keep the directions in
    which the arc leaves the rest of the curve, and the arc resists bending (so it ends in a smooth course with turns of radius about rho
    SP at the ends, not in the chord, which would leave the rest with a corner).  All states are simple"""
    from scipy.linalg import solve_banded
    M = len(c); N = max(M, 160); q = E.resample_open(c, N); out = [c]; t0 = q[1] - q[0]; t0 = t0 / max(1e-12, np.linalg.norm(t0)); t1 = q[-1] - q[-2]; t1 = t1 / max(1e-12, np.linalg.norm(t1))
    dt = 2e-6; mu = (rho * SPW) ** 2
    for it in range(n):
        h = np.linalg.norm(np.diff(q, axis=0), axis=1).mean(); q[1] = q[0] + h * t0; q[-2] = q[-1] - h * t1
        a = dt / h ** 2; b = mu * dt / h ** 4; k = N - 4                                    # unknowns: the points 2 .. N - 3
        ab = np.zeros((5, k)); ab[0, 2:] = b; ab[1, 1:] = -a - 4 * b; ab[2] = 1 + 2 * a + 6 * b; ab[3, :-1] = -a - 4 * b; ab[4, :-2] = b
        rhs = q[2:-2].copy(); rhs[0] += (a + 4 * b) * q[1] - b * q[0]; rhs[1] += -b * q[1]; rhs[-1] += (a + 4 * b) * q[-2] - b * q[-1]; rhs[-2] += -b * q[-2]
        p = q.copy(); p[2:-2] = solve_banded((2, 2), ab, rhs); p = E.resample_open(p, N)
        if not E.simple(p): break
        mv = np.abs(p - q).max(); q = p; out.append(E.resample_open(q, M)); dt *= ratio
        if it > 20 and mv < 2e-4 * SPW: break
    return out


def path_c(o, r, rho=1.4, tight=False):
    """as path, with arcs that are pulled tight with clamped ends (flow_c).  Where the two places wind differently around an end, the
    tight arcs have a small hook there on different sides, and the arcs between them are not simple at the moment when the hook changes
    its side: these arcs (at most a quarter, in one run) are left out, if the arc jumps by at most 2.5 SP there"""
    A, B = flow_c(o, rho), flow_c(r, rho)
    js = list(range(0, max(len(A), len(B)), 4)) + [max(len(A), len(B)) - 1]
    for j in (js[::-1] if tight else js):                          # tight: the arcs are pulled tight first, so the hook changes its side on a short way
        a, b = A[min(j, len(A) - 1)], B[min(j, len(B) - 1)]; mid = [(1 - t) * a + t * b for t in np.linspace(0, 1, 61)]; ok = np.array([E.simple(m) for m in mid])
        if not ok[0] or not ok[-1]: continue
        bad = np.flatnonzero(~ok)
        if len(bad) and (len(bad) > 15 or bad[-1] - bad[0] + 1 != len(bad) or np.abs(mid[bad[0] - 1] - mid[bad[-1] + 1]).max() > 2.5 * SPW): continue
        return A[:min(j, len(A))] + [m for m, g in zip(mid, ok) if g] + B[:min(j, len(B))][::-1]
    return None


def path(o, r):
    """a list of simple arcs from o to r, close to each other (as embed_arcs.path), or None"""
    A, B = flow(o), flow(r)
    for j in range(0, max(len(A), len(B)), 3):
        a, b = A[min(j, len(A) - 1)], B[min(j, len(B) - 1)]
        mid = [(1 - t) * a + t * b for t in np.linspace(0, 1, 61)]
        if all(E.simple(m) for m in mid):
            return A[:min(j, len(A))] + mid + B[:min(j, len(B))][::-1]
    return None


SPW = 0.02             # the unit of the curves (the distance of two strands of a tight picture)


def _turn(q, w=0.5 * SPW):
    """the turn of the open arc q at its points: between the chords over w before and after (degrees; 0 near the ends)"""
    S = np.r_[0, np.cumsum(np.linalg.norm(np.diff(q, axis=0), axis=1))]; f = lambda y: np.stack([np.interp(y, S, q[:, 0]), np.interp(y, S, q[:, 1])], -1)
    ok = (S > w) & (S < S[-1] - w); v1 = q - f(S - w); v2 = f(S + w) - q
    t = np.degrees(np.arccos(np.clip((v1 * v2).sum(1) / np.maximum(1e-12, np.linalg.norm(v1, axis=1) * np.linalg.norm(v2, axis=1)), -1, 1))); t[~ok] = 0.0; return t


def flip_path(o, r):
    """If the old and the new place of an arc turn around an end of the arc in opposite directions (a small hook on either side), the
    arcs between them (the mean of the two places with weights 1 - t and t) have a hook that gets smaller, is a needle for t = 1/2 and
    grows again on the other side: the end of the arc looks pointed for a large part of the motion.  A needle at one moment cannot be
    avoided (the two places wind differently around the end), but it can be short: near such a place the weight runs through 1/2
    quickly (t is replaced by 1/2 + sign(2t - 1) |2t - 1|^(1/3) / 2), so the hook keeps its size for most of the time.
    Returns the list of arcs, or None if the mean of the two places has no corner or the arcs are not simple"""
    M = len(o); m = 0.5 * (o + r); t = _turn(m); idx = np.flatnonzero(t > 50.0)
    if len(idx) == 0: return None
    Lm = 0.5 * (np.linalg.norm(np.diff(o, axis=0), axis=1).sum() + np.linalg.norm(np.diff(r, axis=0), axis=1).sum()) / (M - 1); lam = np.zeros(M)
    for c in idx:
        d = np.abs(np.arange(M) - c) * Lm / (8.0 * SPW); lam = np.maximum(lam, np.where(d < 0.5, 1.0, np.where(d < 1.0, 0.5 + 0.5 * np.cos(np.pi * (d - 0.5) / 0.5), 0.0)))
    ts = np.unique(np.r_[np.linspace(0, 1, 61), 0.5 + np.linspace(-0.1, 0.1, 81)]); wp = lambda x: 0.5 + 0.5 * np.sign(2 * x - 1) * abs(2 * x - 1) ** (1.0 / 3.0); out = []
    for x in ts:
        tau = ((1 - lam) * x + lam * wp(x))[:, None]; out.append((1 - tau) * o + tau * r)
    return out if all(E.simple(q) for q in out) else None


def sharp_share(w, Pr, k):
    """how pointed the arcs of the path w are: for every arc the sharpest turn inside it or at its two ends (between the rest of the
    curve Pr[k:] and the arc, over chords of 0.5 SP).  Returns (share of the way with a turn over 45 degrees, over 90 degrees, sharpest)"""
    n = len(Pr); un = lambda v: v / max(1e-12, np.linalg.norm(v)); ys = []
    for end in (0, 1):
        rr = Pr[[(0 - i) % n for i in range(0, 40)]] if end == 0 else Pr[[(k + i) % n for i in range(0, 40)]]; S2 = np.r_[0, np.cumsum(np.linalg.norm(np.diff(rr, axis=0), axis=1))]
        ys.append(np.array([np.interp(0.5 * SPW, S2, rr[:, 0]), np.interp(0.5 * SPW, S2, rr[:, 1])]))
    sh = []
    for q in w:
        m = _turn(q).max()
        for end in (0, 1):
            a = q if end == 0 else q[::-1]; S = np.r_[0, np.cumsum(np.linalg.norm(np.diff(a, axis=0), axis=1))]; x = np.array([np.interp(0.5 * SPW, S, a[:, 0]), np.interp(0.5 * SPW, S, a[:, 1])])
            m = max(m, float(np.degrees(np.arccos(np.clip(un(a[0] - ys[end]) @ un(x - a[0]), -1, 1)))))
        sh.append(m)
    sh = np.array(sh); hd = np.array([np.abs(x - y).max() for x, y in zip(w, w[1:])]); wt = np.r_[hd, hd[-1:]]; wt = wt / max(1e-12, wt.sum())
    return float((wt * (sh > 45)).sum()), float((wt * (sh > 90)).sum()), float(sh.max())


def slow_sweep(seg, log):
    """seg: the frames of one Reidemeister move in which one arc (the first k points) moves from o to r"""
    P0 = seg[0]['P'].astype(float); k = int(mask(seg[0]['hl'], len(P0)).sum()); arc = lambda r: r['P'][:k + 1].astype(float)
    o, r_ = arc(seg[0]), arc(seg[-1]); tol = 1e-5 * float(np.ptp(P0, axis=0).max())
    a = 0
    while a + 1 < len(seg) and np.abs(arc(seg[a + 1]) - o).max() < tol:
        a += 1
    b = len(seg) - 1
    while b - 1 > a and np.abs(arc(seg[b - 1]) - r_).max() < tol:
        b -= 1
    old = seg[a + 1:b]
    if not old:
        return seg, 0
    lin = [(1 - t) * o + t * r_ for t in np.linspace(0, 1, 61)]
    if all(E.simple(q) for q in lin):
        w = flip_path(o, r_) if os.environ.get('FLIP', '0') == '1' else None
        if w is not None: log(f'   {key(seg[0])}: the hook at an end of the arc changes its side quickly (sharpest turn of the mean of the two places {_turn(0.5 * (o + r_)).max():.0f} degrees)')
        else: w = lin[::3]
    else:                                                          # the least pointed of: the arc pulled tight with clamped ends (two stiffnesses), the path as before
        cands = []
        for tag, f in (('clamped ends, 1.4 SP', lambda: path_c(o, r_, 1.4)), ('clamped ends, 3 SP', lambda: path_c(o, r_, 3.0)), ('clamped ends, 3 SP, pulled tight first', lambda: path_c(o, r_, 3.0, True)), ('clamped ends, 5 SP, pulled tight first', lambda: path_c(o, r_, 5.0, True)), ('clamped ends, 8 SP, pulled tight first', lambda: path_c(o, r_, 8.0, True)), ('as before', lambda: path(o, r_))):
            if os.environ.get('CLAMP', '1') != '1' and tag != 'as before': continue
            try: w_ = f()
            except Exception as e_: w_ = None; log(f'   {key(seg[0])}: path ({tag}): {e_!r}')
            if w_ is not None: cands.append((sharp_share(w_, seg[a]['P'].astype(float), k), tag, w_))
        w = None
        if cands:
            (sc_, tag, w) = min(cands, key=lambda c: c[0][0] + 0.5 * c[0][1])
            log(f'   {key(seg[0])}: path of the arc: ' + '; '.join('%s: %.0f %% of the way with a turn over 45 degrees, %.0f %% over 90' % (t_, 100 * c_[0], 100 * c_[1]) for c_, t_, _ in cands) + f' -> {tag}')
    if w is None:
        log('   no path', key(seg[0])); return seg, 0
    sc = float(np.median([r['s'] for r in old])); fine = lambda q: np.vstack([q[:-1] + (q[1:] - q[:-1]) * u for u in (0.0, 0.25, 0.5, 0.75)] + [q[-1:]])
    # how far the arc moves from one state to the next: the largest distance of a point of one arc from the other arc
    # (the points also slide along the arc, which is not seen)
    hd = lambda p, q: max(cKDTree(fine(p)).query(q)[0].max(), cKDTree(fine(q)).query(p)[0].max())
    s = np.r_[0, np.cumsum([max(hd(q1, q2), 1e-9) for q1, q2 in zip(w, w[1:])])]
    px = s[-1] * sc; s = s / s[-1]
    n = int(np.clip(math.ceil(1.6 * px / VMAX), 22, 360)); new = []; snaps = [0]
    for j in range(n):
        t = ease((j + 1) / n); m = min(np.searchsorted(s, t, side='right') - 1, len(w) - 2); u = (t - s[m]) / max(s[m + 1] - s[m], 1e-12)
        q = (1 - u) * w[m] + u * w[m + 1]; f = (j + 1) / n; src = old[min(int(f * len(old)), len(old) - 1)]
        P = src['P'].astype(float).copy(); P[:k] = q[:-1]; fr = copy(src, P)
        if not E.simple(fr['P'][:k + 1].astype(float)):
            fr['P'][:k] = (w[m] if u < 0.5 else w[m + 1])[:-1]; snaps[0] += 1
        fr['c'] = (1 - f) * seg[a]['c'] + f * seg[b]['c']; fr['s'] = float(seg[a]['s'] ** (1 - f) * seg[b]['s'] ** f)
        new.append(fr)
    if snaps[0]:
        log(f'   {key(seg[0])}: {snaps[0]} of {n} frames show a state of the path (the arc between two states is not simple)')
    return seg[:a + 1] + new + seg[b:], len(new) - len(old)


def dense(P, h):
    Pc = np.r_[P, P[:1]]; d = np.linalg.norm(np.diff(Pc, axis=0), axis=1); S = np.r_[0, np.cumsum(d)]; u = np.arange(0, S[-1], h)
    return np.stack([np.interp(u, S, Pc[:, 0]), np.interp(u, S, Pc[:, 1])], 1)


def runs(m):
    """the pieces of the curve on which the mask is constant; gaps of at most three points in a highlighted piece are closed"""
    m = m.copy(); b = np.r_[0, np.flatnonzero(m[1:] != m[:-1]) + 1, len(m)]
    for i in range(1, len(b) - 2):
        if not m[b[i]] and b[i + 1] - b[i] <= 3:
            m[b[i]:b[i + 1]] = True
    b = np.r_[0, np.flatnonzero(m[1:] != m[:-1]) + 1, len(m)]
    return [(int(b[i]), int(b[i + 1])) for i in range(len(b) - 1)], [bool(m[i]) for i in b[:-1]]


def onto(p, q):
    """the frame p with the points of q: both curves consist of the same highlighted and not highlighted pieces, in the
    same order; each piece of p gets as many points as the piece of q, at the same fractions of its length.  None if
    the pieces do not correspond."""
    n, m = len(p['P']), len(q['P'])
    if p['hl'] is None or q['hl'] is None or p['cut'] is not None or q['cut'] is not None:
        return None
    (rp, vp), (rq, vq) = runs(mask(p['hl'], n)), runs(mask(q['hl'], m))
    if vp != vq:
        return None
    A, zA = np.r_[p['P'].astype(float), p['P'][:1].astype(float)], np.r_[p['z'].astype(float), p['z'][:1].astype(float)]; P, z = [], []
    B = np.r_[q['P'].astype(float), q['P'][:1].astype(float)]; length = lambda x: np.r_[0, np.cumsum(np.linalg.norm(np.diff(x, axis=0), axis=1))]
    for (a0, a1), (b0, b1) in zip(rp, rq):
        seg = A[a0:a1 + 1]; zs = zA[a0:a1 + 1]; S = length(seg); T = length(B[b0:b1 + 1])
        u = T[:-1] / max(T[-1], 1e-12) * S[-1]                    # at the same fractions of the length as the points of q
        P.append(np.stack([np.interp(u, S, seg[:, 0]), np.interp(u, S, seg[:, 1])], 1)); z.append(np.interp(u, S, zs))
    return np.vstack(P), np.concatenate(z)


def moved(p, q, still=np.inf):
    """how far the curve moves from the frame p to the frame q, in units of the curve: the largest distance between a piece
    of p and the corresponding piece of q (pieces: highlighted or not), as sets of points; None if the pieces do not correspond"""
    n, m = len(p['P']), len(q['P'])
    if p['hl'] is None or q['hl'] is None:
        return None
    (rp, vp), (rq, vq) = runs(mask(p['hl'], n)), runs(mask(q['hl'], m))
    if vp != vq:
        return None
    A, B = np.r_[p['P'].astype(float), p['P'][:1].astype(float)], np.r_[q['P'].astype(float), q['P'][:1].astype(float)]; d = 0.0
    fine = lambda x: np.vstack([x[:-1] + (x[1:] - x[:-1]) * u for u in (0.0, 0.25, 0.5, 0.75)] + [x[-1:]])
    for (a0, a1), (b0, b1), v in zip(rp, rq, vp):
        x, y = A[a0:a1 + 1], B[b0:b1 + 1]
        if len(x) == len(y) and np.array_equal(x, y):
            continue
        e = max(cKDTree(fine(x)).query(y)[0].max(), cKDTree(fine(y)).query(x)[0].max())
        if not v and e > still:
            return None                                          # a piece that is not highlighted moves: other pieces, or a deformation of the whole curve
        d = max(d, e)
    return d


def limit(seg):
    """add frames by linear interpolation where the curve moves by more than VMAX pixels between two frames"""
    out = [seg[0]]; added = 0
    for p, q in zip(seg, seg[1:]):
        if len(p['P']) != len(q['P']) and 'blend' not in p and 'blend' not in q and p['rings'] and q['rings']:
            B = q['P'].astype(float); s = math.sqrt(p['s'] * q['s']); dn = cKDTree(dense(p['P'].astype(float), 2.0 / s)).query(B)[0].max() * s
            r = onto(p, q) if VMAX < dn < 0.25 * np.ptp(B, axis=0).max() * s else None
            d = moved(p, q, 2.0 / s) if r is not None else None
            d = None if d is None else d * s
            if d is not None and d < 0.25 * np.ptp(B, axis=0).max() * s:
                A, zA = r; m = min(int(math.ceil(d / VMAX)) - 1, 40); n0 = len(fastgeom.intersections(p['P'].astype(float))[0]); n1 = len(fastgeom.intersections(B)[0]); new = []
                for i in range(m):
                    f = (i + 1) / (m + 1); fr = copy(q, (1 - f) * A + f * B, (1 - f) * zA + f * q['z'].astype(float))
                    fr['c'] = (1 - f) * p['c'] + f * q['c']; fr['s'] = float(p['s'] ** (1 - f) * q['s'] ** f)
                    for nm in ('glow_a', 'tint_a'):
                        fr[nm] = float((1 - f) * p[nm] + f * q[nm])
                    new.append(fr)
                if all(min(n0, n1) <= len(fastgeom.intersections(fr['P'].astype(float))[0]) <= max(n0, n1) for fr in new):   # no other crossings in between
                    out += new; added += m
        if len(p['P']) == len(q['P']) and 'blend' not in p and 'blend' not in q and all(
                (p[m] is None) == (q[m] is None) and (p[m] is None or np.array_equal(p[m], q[m])) for m in ('hl', 'cut')):
            A, B = p['P'].astype(float), q['P'].astype(float); s = math.sqrt(p['s'] * q['s'])
            d = np.linalg.norm(B - A, axis=1).max() * s
            if VMAX < d < 0.25 * np.ptp(A, axis=0).max() * s:
                dn = cKDTree(dense(A, 2.0 / s)).query(B)[0].max() * s            # the curve really moves (not only its points)
                dp = moved(p, q); d = d if dp is None else min(d, dp * s)
                if dn > VMAX and d > VMAX:
                    m = min(int(math.ceil(d / VMAX)) - 1, 40)
                    for i in range(m):
                        f = (i + 1) / (m + 1); fr = copy(q, (1 - f) * A + f * B, (1 - f) * p['z'].astype(float) + f * q['z'].astype(float))
                        fr['c'] = (1 - f) * p['c'] + f * q['c']; fr['s'] = float(p['s'] ** (1 - f) * q['s'] ** f)
                        for nm in ('glow_a', 'tint_a'):
                            fr[nm] = float((1 - f) * p[nm] + f * q[nm])
                        out.append(fr)
                    added += m
        out.append(q)
    return out, added


def speed(rec, log):
    out, i, add = [], 0, [0, 0]
    while i < len(rec):
        j = i
        while j < len(rec) and key(rec[j]) == key(rec[i]):
            j += 1
        shot = rec[i:j]; i = j
        if shot[0]['hl'] is None and not shot[0]['rings']:
            out += shot; continue
        # the frames of a Reidemeister move with a tinted region, in which the first points of the curve are the moving arc
        t0 = next((m for m, r in enumerate(shot) if r['tint'] is not None), None)
        if t0 is not None and not shot[0]['rings'] and 'middle' not in key(shot[0])[0]:
            t1 = t0
            while t1 < len(shot) and shot[t1]['tint'] is not None:
                t1 += 1
            seg = shot[t0:t1]
            if all(len(r['P']) == len(seg[0]['P']) and r['hl'] is not None for r in seg):
                seg, n = slow_sweep(seg, log); add[0] += n; out += shot[:t0] + seg + shot[t1:]; continue
        shot, n = limit(shot); add[1] += n; out += shot
    return out, add


# ---------------------------------------------------------------- 2. camera
def box_cam(lo, hi, pad_px):
    """the view that shows the box with a border of pad_px pixels"""
    w = np.maximum(hi - lo, 1e-9); s = min((X1 - X0 - 2 * pad_px) / w[0], (Y1 - Y0 - 2 * pad_px) / w[1])
    return (lo + hi) / 2, s


def camera(out, log, k=1.0):
    """k: the frames were made k times faster (retime); the camera then changes k times faster per frame"""
    SIGMA_, ZOOM_ = SIGMA / k, ZOOM * k
    files = sorted(glob.glob(f'{out}/part_*.pkl')); F = []                 # one entry per frame
    a, b, prev, jumps = 1.0, np.zeros(2), None, []                          # X = a P + b: coordinates in which nothing jumps
    for fi, f in enumerate(files):
        rec = pickle.load(open(f, 'rb'))
        for ri, r in enumerate(rec):
            P = r['P'].astype(float); lo, hi = P.min(0), P.max(0); size = (hi - lo).max()
            if 'sim' in r:                                                   # found in an earlier call (before frames were left out)
                if r['sim'][0] != a:
                    jumps.append((fi, ri, round(a / r['sim'][0], 3)))
                a, b = r['sim'][0], np.array(r['sim'][1], float)
            elif prev is not None and 'blend' not in r:
                plo, phi, pP = prev; kk = (hi - lo) / np.maximum(phi - plo, 1e-12)
                if np.abs(kk - 1).max() > 0.004 or np.abs((lo + hi) / 2 - (plo + phi) / 2).max() > 0.004 * size:
                    k_ = float(kk.mean()); m = (plo + phi) / 2 - (lo + hi) / 2 / k_; sub = P[::max(1, len(P) // 300)]
                    d0 = np.median(cKDTree(dense(pP, np.ptp(pP, axis=0).max() / 2000)).query(sub)[0])
                    d1 = np.median(cKDTree(dense((pP - m) * k_, size / 2000)).query(sub)[0])
                    if d1 < 0.4 * d0 and d1 < 0.008 * size:                   # the geometry was replaced by (P - m) k
                        b = a * m + b; a = a / k_; jumps.append((fi, ri, round(k_, 3)))
            prev = (lo, hi, P)
            n = len(P); hl = mask(r['hl'], n); act = []; ring = None
            if r['rings']:
                c_, rad, _ = r['rings'][0]; ring = (a * np.asarray(c_, float) + b, a * float(rad))
            else:
                if hl is not None and hl.any():
                    act.append(P[hl])
                if r['tint'] is not None and r['tint_a'] > 0.01:
                    act.append(r['tint'].astype(float))
            A = np.vstack(act) if act else None
            F.append(dict(f=fi, k=ri, key=key(r), lo=a * lo + b, hi=a * hi + b, a=a, b=b.copy(), ring=ring,
                          box=None if A is None else (a * A.min(0) + b, a * A.max(0) + b), s_rec=r['s'] / a, c_rec=a * r['c'] + b,
                          P=(a * P + b).astype(np.float32) if ring is not None else None, fixed=fi == 0 or 'blend' in r))
    N = len(F); log(f'{N} frames; the geometry was rescaled {len(jumps)} times')
    full = [box_cam(e['lo'], e['hi'], 0.0) for e in F]
    for e, (cF, sF) in zip(F, full):
        e['g'] = e['s_rec'] / sF
    # in the frames of a 4-move: the points that move (compared with the frame before and the frame after)
    for t, e in enumerate(F):
        if e['ring'] is None:
            continue
        mv = []; thr = 1.2 / e['s_rec']
        for u in (t - 1, t + 1):
            if 0 <= u < N and F[u]['P'] is not None:
                d = cKDTree(dense(F[u]['P'].astype(float), 2.0 / e['s_rec'])).query(e['P'].astype(float))[0]
                if (d > thr).any():
                    mv.append(e['P'][d > thr].astype(float))
        c_, rad = e['ring']; lo, hi = c_ - rad, c_ + rad
        if mv:
            M = np.vstack(mv); far = np.linalg.norm(M - c_, axis=1) < 12 * rad       # not the far side of the diagram
            if far.any():
                lo, hi = np.minimum(lo, M[far].min(0)), np.maximum(hi, M[far].max(0))
        e['box'] = (lo, hi)
    for e in F:
        e['P'] = None
    # the regions of all frames at most W frames away: the view of a frame contains them (the filter in time looks that far)
    W = int(math.ceil(3 * SIGMA_)); blo = np.full((N, 2), np.inf); bhi = np.full((N, 2), -np.inf)
    for t, e in enumerate(F):
        if e['box'] is not None and not e['fixed']:
            blo[t], bhi[t] = e['box']
    elo = minimum_filter1d(blo, 2 * W + 1, axis=0, mode='constant', cval=np.inf); ehi = maximum_filter1d(bhi, 2 * W + 1, axis=0, mode='constant', cval=-np.inf)
    # the shots (frames with the same captions) and how far the recorded camera zoomed in
    tc = np.zeros((N, 2)); ts = np.zeros(N); i = 0
    while i < N:
        j = i
        while j < N and F[j]['key'] == F[i]['key'] and F[j]['f'] == F[i]['f']:
            j += 1
        G = float(np.percentile([F[t]['g'] for t in range(i, j)], 95))
        for t in range(i, j):
            e = F[t]; cF, sF = full[t]
            if e['fixed']:
                tc[t], ts[t] = e['c_rec'], e['s_rec']; continue
            if e['box'] is None:
                if np.isfinite(elo[t]).all():
                    cF, sF = box_cam(np.minimum(e['lo'], elo[t]), np.maximum(e['hi'], ehi[t]), 0.0)
                tc[t], ts[t] = cF, sF; continue
            # in a 4-move the view waits until the arcs have arrived; otherwise it shows the region of the whole move
            lo, hi = elo[t].copy(), ehi[t].copy()
            if e['ring'] is None:
                bx = [F[u]['box'] for u in range(i, j) if F[u]['box'] is not None and F[u]['ring'] is None]
                lo = np.minimum(lo, np.min([x[0] for x in bx], axis=0)); hi = np.maximum(hi, np.max([x[1] for x in bx], axis=0))
            cB, sB = box_cam(lo, hi, PAD)
            L, H = np.minimum(e['lo'], lo), np.maximum(e['hi'], hi)            # the diagram and the place to which the arc moves
            cF, sF = box_cam(L, H, 0.0)
            if e['ring'] is not None:
                s = min(sB, max(G * sF, min(RING / e['ring'][1], 4 * G * sF)))
            else:
                s = min(sB, G * sF)
            if s < 1.12 * sF:
                tc[t], ts[t] = cF, sF; continue
            hw = np.array([(X1 - X0) / 2 / s, (Y1 - Y0) / 2 / s]); c = cB.copy()
            for d in range(2):                                                 # do not look past the border of the diagram
                c[d] = (L[d] + H[d]) / 2 if 2 * hw[d] >= H[d] - L[d] else min(max(c[d], L[d] + hw[d]), H[d] - hw[d])
            tc[t], ts[t] = c, s
        i = j
    # slow changes; the frames of the introduction keep their view
    # (the centre and the width of the view are averaged, so a view between two views that contain a region contains it)
    fx = np.array([e['fixed'] for e in F]); c = tc.copy(); iw = 1 / ts
    first = int(np.argmin(fx)) if not fx.all() else N
    if first < N:
        c[first:] = gaussian_filter1d(tc[first:], SIGMA_, axis=0, mode='nearest'); iw[first:] = gaussian_filter1d(1 / ts[first:], SIGMA_, mode='nearest')
        lead = min(N - first, int(3 * SIGMA_))                                # a smooth start after the fixed frames
        for t in range(lead):
            w = ease((t + 1) / lead); c[first + t] = (1 - w) * tc[first - 1] + w * c[first + t]; iw[first + t] = (1 - w) / ts[first - 1] + w * iw[first + t]
    s = 1 / iw
    # the scale changes by at most ZOOM per frame: where it would change faster, the view is wider (so it still contains the region)
    ls = np.log(s)
    for t in range(first + 1, N):
        ls[t] = min(ls[t], ls[t - 1] + ZOOM_)
    for t in range(N - 2, first - 1, -1):
        ls[t] = min(ls[t], ls[t + 1] + ZOOM_)
    if first < N:
        ls[first:] = gaussian_filter1d(ls[first:], 3.0 / k, mode='nearest')
    s = np.exp(ls)
    if os.environ.get('PACE_DEBUG'):
        pickle.dump(dict(F=F, tc=tc, ts=ts, c=c.copy(), s=s.copy(), full=full), open(os.environ['PACE_DEBUG'], 'wb'))
    # the region in which something happens in this frame must be inside the view
    fixes = 0; shift = 0.0; worst = 1.0
    for t, e in enumerate(F):
        if e['fixed'] or e['box'] is None:
            continue
        lo, hi = e['box']; pad = -3.0                                       # (the area of the camera has a border of its own)
        need = min((X1 - X0 - 2 * pad) / max(hi[0] - lo[0], 1e-9), (Y1 - Y0 - 2 * pad) / max(hi[1] - lo[1], 1e-9))
        if s[t] > need:
            worst = max(worst, s[t] / need); s[t] = need; fixes += 1
        hw = np.array([(X1 - X0) / 2 - pad, (Y1 - Y0) / 2 - pad]) / s[t]; c0 = c[t].copy()
        c[t] = np.minimum(np.maximum(c[t], hi - hw), lo + hw); d = float(np.abs(c[t] - c0).max() * s[t])
        fixes += int(d > 0.5); shift = max(shift, d)
    log(f'the view was corrected in {fixes} frames so that it contains the region of the move (largest shift {shift:.0f} px, largest change of scale {worst:.2f})')
    # 3. the overview: shown while a part of the diagram is outside the view
    # (the picture is drawn in the rectangle 0 <= x <= R.W - 462, 0 <= y <= R.H - R.CAP, which is larger than the area of the camera)
    outside = np.zeros(N); mx, my = (X0 + X1) / 2, (Y0 + Y1) / 2; EDGE = 8.0
    for t, e in enumerate(F):
        l, r_ = (c[t] - e['lo']) * s[t], (e['hi'] - c[t]) * s[t]                # pixels from the centre to the four sides of the diagram
        room = np.array([mx - EDGE, R.W - 462 - EDGE - mx, my - EDGE, R.H - R.CAP - EDGE - my]); ext = np.array([l[0], r_[0], r_[1], l[1]])
        if e['f'] == len(files) - 1 and (ext > room).any():                  # after the last move: the whole curve stays in the picture
            s[t] *= float((room / ext).min()); ext = ext * float((room / ext).min())
        outside[t] = max(0.0, float((ext - room).max()))
    on = (outside > 0.0).astype(float); FADE = int(round(14 / k)); alpha = np.zeros(N)
    for d in range(-FADE, FADE + 1):
        sh = np.roll(on, d)
        if d > 0:
            sh[:d] = 0
        elif d < 0:
            sh[d:] = 0
        alpha = np.maximum(alpha, sh * (1 - abs(d) / (FADE + 1)))
    alpha[fx] = 0.0
    # write
    t = 0
    for fi, f in enumerate(files):
        rec = pickle.load(open(f, 'rb'))
        for r in rec:
            e = F[t]
            if not e['fixed']:
                r['c'] = (c[t] - e['b']) / e['a']; r['s'] = float(s[t] * e['a']); r['inset'] = float(alpha[t])
            r['sim'] = (float(e['a']), (float(e['b'][0]), float(e['b'][1])))
            t += 1
        pickle.dump(rec, open(f + '.tmp', 'wb'), protocol=5); os.replace(f + '.tmp', f)
    return F, c, s, alpha


# ---------------------------------------------------------------- 4. the whole animation, faster
def between(p, q):
    """a frame in the middle between the frames p and q (in time).  The curve is the mean of the two curves if they have
    the same points; if q has other points, each point of q is moved half the way to the nearest point of the curve of p.
    If the two curves are far from each other (the geometry was rescaled, or the picture is redrawn), the frame is q."""
    if 'blend' in p or 'blend' in q:
        return q, 'second'
    A, B = p['P'].astype(float), q['P'].astype(float); s = q['s']; size = float(np.ptp(B, axis=0).max())
    fr = dict(q); kind = 'second'
    if len(A) == len(B) and np.abs(A - B).max() < 0.05 * size:
        fr = copy(q, (A + B) / 2, (p['z'].astype(float) + q['z'].astype(float)) / 2); kind = 'mean'
        hl = mask(q['hl'], len(B)); k = 0 if hl is None else int(hl.sum())
        if k and hl[:k].all() and q['tint'] is not None and not E.simple(fr['P'][:k + 1].astype(float)):
            fr = dict(q); kind = 'second'                         # the moving arc must be a simple arc
    elif abs(np.ptp(A, axis=0).max() / size - 1) < 0.004:
        D = dense(A, 1.0 / s); d, i = cKDTree(D).query(B)
        if d.max() * s < 6.0:
            fr = copy(q, (B + D[i]) / 2); kind = 'nearest'
    for nm in ('glow_a', 'tint_a'):
        fr[nm] = float((p[nm] + q[nm]) / 2)
    return fr, kind


def retime(out, log):
    """two frames out of three: the frames 0, 3, 6, ... and frames in the middle between the frames 1 and 2, 4 and 5, ...
    (1.5 times faster, with equal steps in time)"""
    files = sorted(glob.glob(f'{out}/part_*.pkl')); i = 0; prev = None; count = dict(kept=0, mean=0, nearest=0, second=0); big = 0
    for f in files:
        new = []
        for r in pickle.load(open(f, 'rb')):
            if i % 3 == 0:
                new.append(r); count['kept'] += 1
            elif i % 3 == 2:
                fr, kind = between(prev, r); new.append(fr); count[kind] += 1
                if kind == 'second' and 'blend' not in r and abs(np.ptp(prev['P'].astype(float), axis=0).max() / np.ptp(r['P'].astype(float), axis=0).max() - 1) < 0.004:
                    big += 1
            prev = r; i += 1
        pickle.dump(new, open(f + '.tmp', 'wb'), protocol=5); os.replace(f + '.tmp', f)
    log(f'faster: {i} -> {sum(count.values())} frames; {count["kept"]} frames kept, in the middle between two frames: {count["mean"]} means, '
        f'{count["nearest"]} with nearest points, {count["second"]} times the second frame (of these, {big} without a rescaling)')


def main():
    work, out = sys.argv[1], sys.argv[2]; os.makedirs(out, exist_ok=True)
    lf = open(f'{out}/pace.log', 'a'); log = lambda *x: (print(*x, flush=True), print(*x, file=lf, flush=True))
    for f in sorted(glob.glob(f'{work}/part_*.pkl')):
        g = f'{out}/{os.path.basename(f)}'; pickle.dump(pickle.load(open(f, 'rb')), open(g, 'wb'), protocol=5)
    camera(out, lambda *x: None)                                             # the scales, which the speed on the screen depends on
    for g in sorted(glob.glob(f'{out}/part_*.pkl'))[1:]:                     # not the introduction
        rec = pickle.load(open(g, 'rb')); n0 = len(rec); rec, add = speed(rec, log)
        pickle.dump(rec, open(g + '.tmp', 'wb'), protocol=5); os.replace(g + '.tmp', g)
        log(f'{os.path.basename(g)}: {n0} -> {len(rec)} frames (arcs of Reidemeister moves {add[0]:+d}, other moves {add[1]:+d})')
    k = float(sys.argv[3]) if len(sys.argv) > 3 else 1.5                     # 1.5: the version of the paper; 1: all frames
    assert k in (1.0, 1.5)
    if k == 1.5:
        retime(out, log)
    camera(out, log, k)                                                      # again, with the new frames


if __name__ == '__main__':
    main()
