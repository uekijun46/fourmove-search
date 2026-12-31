"""a new motion for two arc moves (before move 10, the first; before move 14, the second): the level curves of the harmonic function on the region between the old and the
new place of the arc (1 on the old place, 0 on the new one).  They are simple, stay in the region and are disjoint except for their ends.
python3 sweep10.py DIR PART 'arc move 1 of 5'     (after fix_arc.py)"""
import pickle, sys, numpy as np, cv2, fastgeom
from skimage.measure import find_contours
f = f'{sys.argv[1]}/part_{int(sys.argv[2]):02d}.pkl'; p = pickle.load(open(f, 'rb'))
S = [i for i, r in enumerate(p) if r['mode'] == 'front' and r['meta'][2][0].startswith(sys.argv[3])]
n = len(p[S[0]]['P']); h = np.unpackbits(p[S[0]]['hl'], count=n).astype(bool); st = np.nonzero(h & ~np.roll(h, 1))[0]; assert len(st) == 1
ID = (st[0] + np.arange(h.sum() + 1)) % n; assert h[ID[:-1]].all() and not h[ID[-1]]; M = len(ID)      # the points of the arc; its two ends are fixed
path = lambda P: P[ID].astype(float)
mv = [i for i in S[1:] if np.abs(path(p[i]['P']) - path(p[i - 1]['P'])).max() * p[i]['s'] > 1e-3]
a, b = mv[0] - 1, mv[-1]; C0, C1 = path(p[a]['P']), path(p[b]['P']); print('frames', a, b, 'old', len(C0))
s = p[a]['s']; k = 1.0 * s; lo = np.minimum(C0.min(0), C1.min(0)) - 12 / k
G = lambda C: ((C - lo) * k); g0, g1 = G(C0), G(C1); W, H = (np.maximum(g0.max(0), g1.max(0)) + 14).astype(int)
poly = np.vstack([g0, g1[::-1][1:-1]]).astype(np.float32); ins = np.zeros((H, W), np.uint8)
cv2.fillPoly(ins, [np.round(poly * 16).astype(np.int32)], 1, shift=4)
b0, b1 = np.full((H, W), 255, np.uint8), np.full((H, W), 255, np.uint8)
cv2.polylines(b0, [np.round(g0).astype(np.int32)], False, 0, 1, cv2.LINE_8); cv2.polylines(b1, [np.round(g1).astype(np.int32)], False, 0, 1, cv2.LINE_8)
d0, d1 = (cv2.distanceTransform(x, cv2.DIST_L2, 5) for x in (b0, b1))
free = (ins > 0) & (b0 > 0) & (b1 > 0); u = np.where(d0 < d1, 1.0, 0.0)          # outside: the value of the nearer side
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
idx = -np.ones((H, W), int); idx[free] = np.arange(free.sum()); yy, xx = np.nonzero(free); m = len(yy); rhs = np.zeros(m); R_, C_, V = [np.arange(m)], [np.arange(m)], [np.full(m, 4.0)]
for dy, dx in ((0, 1), (0, -1), (1, 0), (-1, 0)):
    q = idx[yy + dy, xx + dx]; o = q >= 0; R_.append(np.nonzero(o)[0]); C_.append(q[o]); V.append(np.full(o.sum(), -1.0)); rhs[~o] += u[yy[~o] + dy, xx[~o] + dx]
u[free] = spsolve(coo_matrix((np.concatenate(V), (np.concatenate(R_), np.concatenate(C_)))).tocsc(), rhs); val = np.sort(u[free])[::-1]; print('cells', m)
u[~free & (np.minimum(d0, d1) > 4)] = np.nan                   # nothing outside the region


def even(C, N):
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(C, axis=0), axis=1))]; t = np.linspace(0, d[-1], N); return np.c_[np.interp(t, d, C[:, 0]), np.interp(t, d, C[:, 1])]


def level(t):
    c = max(find_contours(np.log(np.maximum(u, t * 1e-3)), np.log(t)), key=len)[:, ::-1]
    if np.linalg.norm(c[0] - g0[0]) + np.linalg.norm(c[-1] - g0[-1]) > np.linalg.norm(c[-1] - g0[0]) + np.linalg.norm(c[0] - g0[-1]):
        c = c[::-1]
    if np.linalg.norm(c[0] - c[-1]) < 2:                          # closed around the region: cannot happen for a disk
        raise ValueError('closed level curve')
    i = int(np.nonzero(np.linalg.norm(c - g0[0], axis=1) < 9)[0].max(initial=0)); j = int(np.nonzero(np.linalg.norm(c - g0[-1], axis=1) < 9)[0].min(initial=len(c) - 1))
    c = np.vstack([g0[:1], c[i:j + 1], g0[-1:]]); c = even(c, M)
    w = 9; ker = np.hanning(w + 2)[1:-1]; ker /= ker.sum(); e = np.pad(c, ((w // 2, w // 2), (0, 0)), 'reflect', reflect_type='odd'); return np.c_[np.convolve(e[:, 0], ker, 'valid'), np.convolve(e[:, 1], ker, 'valid')]


K = b - a; L0 = np.linalg.norm(np.diff(C0, axis=0), axis=1); par = lambda C: np.r_[0, np.cumsum(np.linalg.norm(np.diff(C, axis=0), axis=1))] / np.linalg.norm(np.diff(C, axis=0), axis=1).sum()
bad = 0; prev = C0; step = []; from scipy.spatial import cKDTree
gap = lambda A, B: max(cKDTree(A).query(B)[0].max(), cKDTree(B).query(A)[0].max()) * k
for j in range(1, K):
    x = j / K; e = x * x * (3 - 2 * x); t = float(np.exp(np.interp(e ** 1.35 * m, np.arange(m), np.log(np.maximum(val, 1e-300))))); t = min(max(t, 1e-300), 0.996)     # the area swept so far
    c = level(t) / k + lo
    r = p[a + j]; P = np.array(r['P']); old = path(P); z = np.array(r['z']); zo = z[ID].astype(float); zn = np.interp(par(c), par(old), zo)
    P[ID] = c; z[ID[1:-1]] = zn[1:-1]; r['P'], r['z'] = P, z
    I, _, J, _ = fastgeom.intersections(np.vstack([c, c[-1:] + 1e6, c[:1] + 1e6 + 7])); bad += int(((I < M - 1) & (J < M - 1)).any()); step.append(gap(prev, c)); prev = c
pickle.dump(p, open(f, 'wb')); step.append(gap(prev, C1)); print('largest step between two frames, px:', [round(x) for x in step])
print('frames with an own crossing:', bad)
