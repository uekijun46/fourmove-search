"""joint.py O K [N]: the last picture of part K is moved onto the first picture of part K+1 in N frames (appended to part K).
For a run in which the parts from K+1 on are taken from another run: the two pictures are the same diagram, a few pixels apart."""
import sys, pickle, copy, numpy as np
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
import bclib as B
O, K = sys.argv[1], int(sys.argv[2]); N = int(sys.argv[3]) if len(sys.argv) > 3 else 14
fa, fb = f'{O}/part_{K:02d}.pkl', f'{O}/part_{K + 1:02d}.pkl'; Ra = pickle.load(open(fa, 'rb')); b = pickle.load(open(fb, 'rb'))[0]; a = Ra[-1]
Pa = a['P'].astype(float); T = (b['P'].astype(float) - b['c']) * b['s'] / a['s'] + a['c']          # the picture b in the coordinates of a (same place on the screen)
par, _ = B.locate(T, Pa, 40.0 / a['s'], True, 4); ok = ~np.isnan(par); assert ok.sum() > 0.7 * len(par), 'the pictures do not run along each other'
n_ = len(T); i0 = int(np.argmax(ok)); idx = (i0 + np.arange(len(par) + 1)) % len(par); u = par[idx].copy(); good = ~np.isnan(u)       # the places between are interpolated along the curve
for j in range(1, len(u)):
    if good[j]:
        k = j - 1
        while not good[k]: k -= 1
        u[j] = u[k] + ((u[j] - u[k] + n_ / 2) % n_ - n_ / 2)
u[~good] = np.interp(np.where(~good)[0], np.where(good)[0], u[good]); par = np.empty(len(par)); par[idx[:-1]] = u[:-1] % n_
Q = B.along(T, par); d = np.linalg.norm(Q - Pa, axis=1) * a['s']; print('part %d -> %d: moved by up to %.1f px (mean %.1f) in %d frames' % (K, K + 1, d.max(), d.mean(), N))
import geom
c0 = geom.extract(Pa, a['z'].astype(float))['n']
for i in range(1, N + 1):
    t = i / N; t = t * t * (3 - 2 * t); r = copy.copy(a); P = (1 - t) * Pa + t * Q; assert geom.extract(P, a['z'].astype(float))['n'] == c0, 'crossings change on the way'
    r['P'] = P.astype(a['P'].dtype); Ra.append(r)
pickle.dump(Ra, open(fa, 'wb'), protocol=5); print('frames of part %d: %d' % (K, len(Ra)))
