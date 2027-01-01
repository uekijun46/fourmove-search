"""pace.py (with the paths of arcs21.py), but in the parts named in KEEP (for example KEEP=3-16) the view is fixed:

  * one view for each scene between two tidyings (it shows everything that the scene shows, also the arc on its way), shared by
    consecutive scenes if no scene gets smaller than RATIO of its own best size; scenes run on over the border between two parts;
  * a view changes only during a tidying, in step with the motion of the curve;
  * in a 4-move the view goes closer if this makes the picture larger by ZMIN or more: it goes there in the first ZT frames of the
    scene and comes back in the last ZT frames (the curve does not move in these frames, if the scene is long enough);
  * where a part with a fixed view follows a part without one, the view goes over in the first ZT frames.

pace.camera would instead follow the region of each move with a delay (a filter in time), so that the view moves after the curve.

    KEEP=1-17 python3 pace_local.py WORKDIR OUTDIR 1"""
import sys, os, glob, pickle, math
sys.path.insert(0, '/home/claude/w16')
import numpy as np
import arcs21, pace


def _keep(s):
    out = set()
    for x in s.split(','):
        if '-' in x:
            a, b = x.split('-'); out |= set(range(int(a), int(b) + 1))
        elif x:
            out.add(int(x))
    return out


KEEP = _keep(os.environ.get('KEEP', ''))
_camera = pace.camera
PADPX = float(os.environ.get('PADPX', '22'))      # border around the curve, in pixels
RATIO = float(os.environ.get('RATIO', '0.75'))     # a view is shared by consecutive scenes while it shows each of them at least so large
ZMIN = float(os.environ.get('ZMIN', '1.5'))       # a 4-move is shown closer only if the picture gets larger by this factor
ZMAX = float(os.environ.get('ZMAX', '2.6'))        # and not closer than this
ZT = int(os.environ.get('ZT', '36'))               # frames of a change of the view without a motion of the curve
X0, Y0, X1, Y1 = pace.CAM.area
kind = lambda r: '' if r['meta'] is None or r['meta'][3] is None else r['meta'][3][0][0]
tidy = lambda r: kind(r) == 'tidying'
four = lambda r: '4-move' in kind(r)
ease = lambda x: 0.5 - 0.5 * math.cos(math.pi * min(1.0, max(0.0, x)))


def fitbox(lo, hi):
    w = np.maximum(hi - lo, 1e-9); mx, my = (X0 + X1) / 2, (Y0 + Y1) / 2          # the picture is drawn in 0 <= x <= W - 462, 0 <= y <= H - CAP
    WU = 2 * min(mx, pace.R.W - 462 - mx); HU = 2 * min(my, pace.R.H - pace.R.CAP - my)
    return (lo + hi) / 2, float(min((WU - 2 * PADPX) / w[0], (HU - 2 * PADPX) / w[1]))


def between(v0, v1, u):
    """the view between two views: the width of the view changes linearly in u, and so does the centre (a straight zoom)"""
    (c0, s0), (c1, s1) = v0, v1; iw = (1 - u) / s0 + u / s1; return (1 - u) * np.asarray(c0, float) + u * np.asarray(c1, float), 1 / iw


def runs(mask):
    out = []; i = 0; n = len(mask)
    while i < n:
        j = i
        while j < n and mask[j] == mask[i]:
            j += 1
        out.append((bool(mask[i]), i, j)); i = j
    return out


def views(XP, R, pc, ps, before):
    """XP: the curves of the frames in coordinates in which nothing jumps; R: the frames; pc, ps: the view of pace.camera;
    before: the view of the frame before the first one (None at the beginning).  Returns centres, scales and some numbers"""
    n = len(R); T = np.array([tidy(r) for r in R]); seg = runs(T)
    if seg[0][0]:
        seg.insert(0, (False, 0, 1))
    if seg[-1][0]:
        seg.append((False, n - 1, n))
    H = [x for x in seg if not x[0]]; B = []
    for (_, a, b) in H:
        j_ = seg.index((False, a, b)); a = seg[j_ - 1][1] if j_ > 0 else a; b = seg[j_ + 1][2] if j_ + 1 < len(seg) else b     # with the tidyings before and after it
        lo = np.min([XP[t].min(0) for t in range(a, b)], axis=0); hi = np.max([XP[t].max(0) for t in range(a, b)], axis=0)
        for t in range(a, b):
            if R[t]['tint'] is not None and R[t]['tint_a'] > 0.01:
                q = R[t]['_tint']; lo, hi = np.minimum(lo, q.min(0)), np.maximum(hi, q.max(0))
        B.append((lo, hi))
    V = [None] * len(H); i = 0; groups = 0
    while i < len(H):
        lo, hi = B[i]; best = fitbox(lo, hi)[1]; j = i + 1
        while j < len(H):
            l2, h2 = np.minimum(lo, B[j][0]), np.maximum(hi, B[j][1]); b2 = max(best, fitbox(*B[j])[1])
            if fitbox(l2, h2)[1] < RATIO * b2:
                break
            lo, hi, best = l2, h2, b2; j += 1
        for u in range(i, j):
            V[u] = fitbox(lo, hi)
        groups += 1; i = j
    c = np.zeros((n, 2)); s = np.zeros(n); hk = 0; moved = 0
    for kd, a, b in seg:
        if not kd:
            c[a:b], s[a:b] = V[hk]; hk += 1
        else:
            (c0, s0), (c1, s1) = V[hk - 1], V[hk]
            if abs(s0 - s1) < 1e-9 * s0 and np.abs(c0 - c1).max() < 1e-12:
                c[a:b], s[a:b] = c0, s0; continue
            d = [0.0]
            for t in range(a, b):
                p, q = XP[t - 1], XP[t]; d.append(float(np.abs(p - q).max()) if p.shape == q.shape else 0.0)
            d = np.cumsum(d[1:]); u = d / d[-1] if d[-1] > 0 else np.linspace(0, 1, b - a); moved += 1
            for t in range(a, b):
                c[t], s[t] = between((c0, s0), (c1, s1), u[t - a])
    # the 4-moves: closer, if this helps
    zooms = []
    fm = [(r['meta'][0][0] if four(r) else '') for r in R]; rr = []; i = 0
    while i < n:
        j = i
        while j < n and fm[j] == fm[i]:
            j += 1
        rr.append((fm[i] != '', i, j)); i = j
    for kd, a, b in rr:                                            # (one 4-move at a time: the title of the scene names it)
        if not kd:
            continue
        tm = a + int(np.argmax(ps[a:b])); Z = (pc[tm].copy(), float(min(ps[tm], ZMAX * s[a])))
        if Z[1] < ZMIN * s[a] or b - a < 3 * ZT:
            zooms.append((a, b, 1.0)); continue
        # the view Z must lie inside the fixed view (it does not look past its border)
        hwV = np.array([(X1 - X0) / 2, (Y1 - Y0) / 2]) / s[a]; hwZ = np.array([(X1 - X0) / 2, (Y1 - Y0) / 2]) / Z[1]
        Zc = np.minimum(np.maximum(Z[0], c[a] - (hwV - hwZ)), c[a] + (hwV - hwZ)); Z = (Zc, Z[1]); still = 0
        for t in range(a, b):
            u = min(ease((t - a + 1) / ZT), ease((b - 1 - t) / ZT)); base = (c[t].copy(), float(s[t]))
            c[t], s[t] = between(base, Z, u)
            if u < 1 and t > a and XP[t].shape == XP[t - 1].shape and np.abs(XP[t] - XP[t - 1]).max() * s[t] > 0.3:
                still += 1
        zooms.append((a, b, round(Z[1] / base[1], 2), still))
    # a smooth start after a part with another kind of view
    lead = 0
    if before is not None and (abs(before[1] / s[0] - 1) > 0.002 or np.abs(before[0] - c[0]).max() * s[0] > 1.0):
        lead = min(ZT, n)
        for t in range(lead):
            c[t], s[t] = between(before, (c[t].copy(), float(s[t])), ease((t + 1) / lead))
    out = 0; mx, my = (X0 + X1) / 2, (Y0 + Y1) / 2
    for t in range(n):
        q = (XP[t] - c[t]) * s[t]
        out += bool((q[:, 0] < -mx + 4).any() or (q[:, 0] > pace.R.W - 462 - mx - 4).any() or (q[:, 1] > my - 4).any() or (q[:, 1] < -(pace.R.H - pace.R.CAP - my) + 4).any()
                    or (q[:, 1] > pace.R.H - pace.R.CAP - my - 4).any() or (q[:, 1] < -my + 4).any())
    return c, s, dict(scenes=len(H), views=groups, tidyings_with_a_change_of_view=moved, scales=[round(v[1]) for v in V], zooms=zooms, lead=lead, frames_with_curve_outside_picture=out)


def camera(out, log, k=1.0):
    F, pc, ps, alpha = _camera(out, log, k)                       # (the view of pace.camera, in the coordinates X = a P + b)
    files = sorted(glob.glob(f'{out}/part_*.pkl')); part = [int(os.path.basename(f)[5:7]) for f in files]
    first = {}
    for t, e in enumerate(F):
        first.setdefault(e['f'], t)
    fi = 0
    while fi < len(files):
        if part[fi] not in KEEP:
            fi += 1; continue
        fj = fi
        while fj < len(files) and part[fj] in KEEP:
            fj += 1
        recs = [pickle.load(open(files[u], 'rb')) for u in range(fi, fj)]; R = [r for rec in recs for r in rec]; t0 = first[fi]; n = len(R)
        assert F[t0]['f'] == fi and F[t0]['k'] == 0 and F[t0 + n - 1]['f'] == fj - 1 and F[t0 + n - 1]['k'] == len(recs[-1]) - 1
        XP = []
        for t, r in enumerate(R):
            a, b = r['sim'][0], np.array(r['sim'][1], float); XP.append(a * r['P'].astype(float) + b)
            if r['tint'] is not None and r['tint_a'] > 0.01:
                r['_tint'] = a * r['tint'].astype(float) + b
        c, s, info = views(XP, R, pc[t0:t0 + n], ps[t0:t0 + n], (pc[t0 - 1].copy(), float(ps[t0 - 1])) if t0 > 0 else None)
        # the overview: shown while a part of the diagram is outside the view (as in pace.camera)
        outside = np.zeros(n); mx, my = (X0 + X1) / 2, (Y0 + Y1) / 2; EDGE = 8.0
        for t in range(n):
            lo, hi = XP[t].min(0), XP[t].max(0); l, r_ = (c[t] - lo) * s[t], (hi - c[t]) * s[t]
            room = np.array([mx - EDGE, pace.R.W - 462 - EDGE - mx, my - EDGE, pace.R.H - pace.R.CAP - EDGE - my]); ext = np.array([l[0], r_[0], r_[1], l[1]])
            outside[t] = max(0.0, float((ext - room).max()))
        on = (outside > 0.0).astype(float); FADE = int(round(14 / k)); al = np.zeros(n)
        for d in range(-FADE, FADE + 1):
            sh = np.roll(on, d)
            if d > 0:
                sh[:d] = 0
            elif d < 0:
                sh[d:] = 0
            al = np.maximum(al, sh * (1 - abs(d) / (FADE + 1)))
        t = 0
        for u, rec in zip(range(fi, fj), recs):
            for r in rec:
                r.pop('_tint', None)
                if 'blend' not in r:
                    a, b = r['sim'][0], np.array(r['sim'][1], float); r['c'] = (c[t] - b) / a; r['s'] = float(s[t] * a); r['inset'] = float(al[t])
                t += 1
            pickle.dump(rec, open(files[u] + '.tmp', 'wb'), protocol=5); os.replace(files[u] + '.tmp', files[u])
        log(f'parts {part[fi]} to {part[fj - 1]}: fixed views {info}')
        fi = fj
    return F, pc, ps, alpha


pace.camera = camera
if __name__ == '__main__':
    pace.main()
