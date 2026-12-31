"""pace.py (with the paths of arcs21.py), but in the parts named in KEEP (for example KEEP=10) the view of the frames is the recorded one:
anim_local.py fixes the view during a move of an arc and changes it only together with a tidying, and pace.camera would replace this
by a view that follows the region of the move with a delay.

    KEEP=10 python3 pace_local.py WORKDIR OUTDIR 1"""
import sys, os, glob, pickle
sys.path.insert(0, '/home/claude/w16')
import numpy as np
import arcs21, pace

KEEP = {int(x) for x in os.environ.get('KEEP', '').split(',') if x}
_camera = pace.camera


PADPX = float(os.environ.get('PADPX', '22'))      # border around the curve, in pixels
RATIO = float(os.environ.get('RATIO', '0.75'))     # a view is shared by consecutive scenes while it shows each of them at least so large
X0, Y0, X1, Y1 = pace.CAM.area
tidy = lambda r: r['meta'][3][0][0] == 'tidying'


def fitbox(lo, hi):
    w = np.maximum(hi - lo, 1e-9); mx, my = (X0 + X1) / 2, (Y0 + Y1) / 2          # the picture is drawn in 0 <= x <= W - 462, 0 <= y <= H - CAP
    WU = 2 * min(mx, pace.R.W - 462 - mx); HU = 2 * min(my, pace.R.H - pace.R.CAP - my)
    return (lo + hi) / 2, float(min((WU - 2 * PADPX) / w[0], (HU - 2 * PADPX) / w[1]))


def views(R):
    """one view for each scene between two tidyings (it shows everything that the scene shows, also the arc on its way), shared by
    consecutive scenes if this costs little size; the view changes only during a tidying, in step with the motion of the curve"""
    n = len(R); T = np.array([tidy(r) for r in R]); seg = []; i = 0
    while i < n:
        j = i
        while j < n and T[j] == T[i]:
            j += 1
        seg.append((bool(T[i]), i, j)); i = j
    if seg[0][0]:
        seg.insert(0, (False, 0, 1))
    if seg[-1][0]:
        seg.append((False, n - 1, n))
    H = [x for x in seg if not x[0]]; B = []
    for hi_, (_, a, b) in enumerate(H):
        j_ = seg.index((False, a, b)); a = seg[j_ - 1][1] if j_ > 0 else a; b = seg[j_ + 1][2] if j_ + 1 < len(seg) else b     # with the tidyings before and after it
        lo = np.min([R[t]['P'].astype(float).min(0) for t in range(a, b)], axis=0); hi = np.max([R[t]['P'].astype(float).max(0) for t in range(a, b)], axis=0)
        for t in range(a, b):
            if R[t]['tint'] is not None and R[t]['tint_a'] > 0.01:
                q = R[t]['tint'].astype(float); lo, hi = np.minimum(lo, q.min(0)), np.maximum(hi, q.max(0))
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
    for kind, a, b in seg:
        if not kind:
            c[a:b], s[a:b] = V[hk]; hk += 1
        else:
            (c0, s0), (c1, s1) = V[hk - 1], V[hk]
            if abs(s0 - s1) < 1e-9 and np.abs(c0 - c1).max() < 1e-12:
                c[a:b], s[a:b] = c0, s0; continue
            d = [0.0]
            for t in range(a, b):
                p, q = R[t - 1]['P'].astype(float), R[t]['P'].astype(float); d.append(float(np.abs(p - q).max()) if p.shape == q.shape else 0.0)
            d = np.cumsum(d[1:]); u = d / d[-1] if d[-1] > 0 else np.linspace(0, 1, b - a); moved += 1
            for t in range(a, b):
                c[t] = c0 + (c1 - c0) * u[t - a]; s[t] = s0 * (s1 / s0) ** u[t - a]
    out = 0
    for t, r in enumerate(R):
        q = (r['P'].astype(float) - c[t]) * s[t]; mx, my = (X0 + X1) / 2, (Y0 + Y1) / 2
        out += bool((q[:, 0] < -mx + 4).any() or (q[:, 0] > pace.R.W - 462 - mx - 4).any() or (q[:, 1] < -(pace.R.H - pace.R.CAP - my) + 4).any() or (q[:, 1] > my - 4).any()
                    or (q[:, 1] > pace.R.H - pace.R.CAP - my - 4).any() or (q[:, 1] < -my + 4).any())
    return c, s, dict(scenes=len(H), views=groups, tidyings_with_a_change_of_view=moved, scales=[round(v[1]) for v in V], frames_with_curve_outside_picture=out)


def camera(out, log, k=1.0):
    res = _camera(out, log, k)
    for f in sorted(glob.glob(f'{out}/part_*.pkl')):
        if int(os.path.basename(f)[5:7]) not in KEEP:
            continue
        R = pickle.load(open(f, 'rb')); c, s, info = views(R)
        for t, r in enumerate(R):
            if 'blend' not in r:
                r['c'], r['s'], r['inset'] = c[t].copy(), float(s[t]), 0.0
        pickle.dump(R, open(f + '.tmp', 'wb'), protocol=5); os.replace(f + '.tmp', f)
        log(f'{os.path.basename(f)}: fixed views {info}')
    return res


pace.camera = camera
if __name__ == '__main__':
    pace.main()
