"""endflow.py O [N]: after the last 4-move, one continuous deformation of the diagram to the circle.
The frames from the tidying after the last 4-move to the round circle are kept as pictures, but played as one motion: no marks, no stops
between the steps, the same speed throughout (measured by how far the curve moves), one caption, a camera that follows smoothly."""
import sys, pickle, numpy as np, os, shutil
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter1d
import bclib as B
O = sys.argv[1]; NF = int(sys.argv[2]) if len(sys.argv) > 2 else 0
for k in (16, 17):
    if not os.path.exists(f'{O}/part_{k}_staged.pkl'): shutil.copy(f'{O}/part_{k}.pkl', f'{O}/part_{k}_staged.pkl')
R16 = pickle.load(open(f'{O}/part_16_staged.pkl', 'rb')); R17 = pickle.load(open(f'{O}/part_17_staged.pkl', 'rb'))
i0 = [s for s in B.runs(R16) if 'idying' in s[0]][-1][1]; assert B.runs(R16)[-1][1] == i0
last = R17[-1]['P']; j1 = max(i for i in range(len(R17)) if R17[i]['P'].shape != last.shape or np.abs(R17[i]['P'] - last).max() > 1e-9) + 2
src = R16[i0:] + R17[:j1]; hold = R17[j1:]; print('frames of the last 4-move kept in part 16:', i0, ' source frames:', len(src), ' frames of the circle at rest:', len(hold))
def dense(P, m=6):
    Q = np.vstack([P, P[:1]]); t = np.arange(len(P) * m) / m; i = t.astype(int); f = (t - i)[:, None]; return Q[i] * (1 - f) + Q[i + 1] * f
def dist(A, Bq): return max(cKDTree(dense(Bq)).query(A)[0].max(), cKDTree(dense(A)).query(Bq)[0].max())
d = np.array([0.0] + [dist(src[i]['P'], src[i - 1]['P']) for i in range(1, len(src))]); D = np.cumsum(d); nz = d[d > 1e-6]
v = float(np.percentile(nz, 60)); N = NF or int(np.clip(D[-1] / v, 150, 420)); print('way of the curve %.2f, moving frames %d of %d, step: median %.4f, 60 %% %.4f, 90 %% %.4f -> %d frames' % (D[-1], len(nz), len(src), np.median(nz), v, np.percentile(nz, 90), N))
ramp = 18; vel = np.minimum(1.0, np.minimum((np.arange(N) + 0.5) / ramp, (N - np.arange(N) - 0.5) / ramp)); u = np.r_[0.0, np.cumsum(vel)[:-1]]; u = u / u[-1] * D[-1]
out = []; interp = 0
for uk in u:
    i = int(min(len(src) - 2, max(0, np.searchsorted(D, uk, side='right') - 1)))
    while i < len(src) - 2 and D[i + 1] - D[i] < 1e-12 and D[i + 1] <= uk: i += 1
    seg = D[i + 1] - D[i]; t = 0.0 if seg < 1e-12 else float(np.clip((uk - D[i]) / seg, 0, 1)); a, b = src[i], src[i + 1]
    r = dict(a if t < 0.5 else b)
    if a['P'].shape == b['P'].shape and np.abs(a['P'] - b['P']).max() < 4 * max(seg, 1e-9) + 1e-9 and 0 < t < 1: r['P'] = (1 - t) * a['P'] + t * b['P']; interp += 1
    out.append(r)
out[-1] = dict(src[-1])
# camera: follows the picture smoothly, from the view of the 4-move to the view of the circle at rest
c0, s0 = np.asarray(R16[i0 - 1]['c'], float), float(R16[i0 - 1]['s']); c1, s1 = np.asarray(hold[0]['c'], float), float(hold[0]['s'])
mid = np.array([(r['P'].max(0) + r['P'].min(0)) / 2 for r in out]); ext = np.array([r['P'].max(0) - r['P'].min(0) for r in out]); fit = np.minimum(np.minimum(700 / ext[:, 1], 620 / ext[:, 0]), s1)
sg = 22.0; padn = int(3 * sg); cm = gaussian_filter1d(np.vstack([np.repeat(c0[None], padn, 0), mid, np.repeat(c1[None], padn, 0)]), sg, axis=0)[padn:-padn]
ls = gaussian_filter1d(np.r_[np.full(padn, np.log(s0)), np.log(fit), np.full(padn, np.log(s1))], sg)[padn:-padn]
k = np.arange(N); sm = lambda x: np.clip(x, 0, 1) ** 2 * (3 - 2 * np.clip(x, 0, 1)); a0 = sm(k / 40.0)[:, None]; a1 = sm((N - 1 - k) / 50.0)[:, None]
cm = c0 * (1 - a0) + cm * a0; cm = c1 * (1 - a1) + cm * a1; ls = np.log(s0) * (1 - a0[:, 0]) + ls * a0[:, 0]; ls = np.log(s1) * (1 - a1[:, 0]) + ls * a1[:, 0]
tag = [s for s in B.runs(R16) if 'idying' in s[0]][-1]; col = R16[i0]['meta'][3][1]
meta = (('After move 16: the diagram is deformed into a circle', '第 16 手の後　図式を円まで連続的に変形する'),
        ('The knot does not change. The crossings disappear one after another.', '結び目は変わらない．交点は順に消える'),
        ('crossings 7 → 0', '交点 7 → 0'), (('isotopy', '変形'), col))
def refine(P, z, m):
    """m points per segment on the closed smooth curve through the points (Catmull-Rom); the heights between the points are interpolated"""
    p0, p1, p2, p3 = np.roll(P, 1, 0), P, np.roll(P, -1, 0), np.roll(P, -2, 0); Q = []; Z = []; z2 = np.roll(z, -1)
    for a_ in range(m):
        t = a_ / m; Q.append(0.5 * ((2 * p1) + (-p0 + p2) * t + (2 * p0 - 5 * p1 + 4 * p2 - p3) * t * t + (-p0 + 3 * p1 - 3 * p2 + p3) * t ** 3)); Z.append((1 - t) * z + t * z2)
    return np.stack(Q, 1).reshape(-1, 2), np.stack(Z, 1).reshape(-1)
fine = 0
for j, r in enumerate(out):
    seg = np.linalg.norm(np.roll(r['P'], -1, 0) - r['P'], axis=1); px = float(np.percentile(seg, 90) * np.exp(ls[j])); m = int(min(6, np.ceil(px / 6.0)))
    if m > 1: r['P'], r['z'] = refine(np.asarray(r['P'], float), np.asarray(r['z'], float), m); fine += 1
print('frames drawn with more points (the corners of the polygon would show):', fine)
for j, r in enumerate(out):
    r.update(hl=None, cut=None, glow=None, glow_a=0.0, tint=None, tint_a=0.0, rings=[], inset=0.0, mode='plain', c=cm[j].copy(), s=float(np.exp(ls[j])), meta=meta, done=16, now=False)
# the view must contain the whole picture
bad = 0
for r in out:
    q = (r['P'] - r['c']) * r['s']; bad += (np.abs(q[:, 0]).max() > 700) or (np.abs(q[:, 1]).max() > 470)
print('interpolated frames %d of %d; frames in which the picture is large in the view: %d' % (interp, N, bad))
pickle.dump(R16[:i0], open(f'{O}/part_16.pkl', 'wb')); pickle.dump(out + hold, open(f'{O}/part_17.pkl', 'wb')); print('part 16: %d -> %d frames, part 17: %d -> %d frames' % (len(R16), i0, len(R17), len(out) + len(hold)))
