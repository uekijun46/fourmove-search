"""Make the moving arc of every Reidemeister move embedded in all frames.

    python3 embed_arcs.py WORKDIR [PART ...]   # changes WORKDIR/part_NN.pkl in place; called after anim_explicit.py

anim_explicit.py moves a lifted arc from its old place o to its new place r by linear interpolation, and in between the
arc may cross itself for a few frames.  Here these frames are replaced: o and r are shortened by the curve shortening
flow (with fixed ends), which keeps a simple arc simple, until the linear interpolation between the shortened arcs is
simple; the arc then moves o -> shortened o -> shortened r -> r.
"""
import sys, os, glob, pickle
import numpy as np
from scipy.linalg import solveh_banded
import fastgeom
from move import resample_open


def simple(q):
    I, T, J, U = fastgeom.intersections(q)            # the closing segment (from the last point to the first) does not count
    return not np.any((I < len(q) - 1) & (J < len(q) - 1))


def clean(q):
    """cut off tiny loops (a few sample points) that the resampling of a route can leave near its ends"""
    n, p = len(q), q
    while True:
        I, T, J, U = fastgeom.intersections(p); m = (I < len(p) - 1) & (J < len(p) - 1)
        if not m.any():
            return p if len(p) == n else resample_open(p, n)
        k = np.flatnonzero(m)[np.argmin((J - I)[m])]; i, j = I[k], J[k]
        assert j - i <= 4, 'a large loop'
        p = np.vstack([p[:i + 1], (1 - T[k]) * p[i] + T[k] * p[i + 1], p[j + 1:]])


def flow(c, n=70):
    """states of the curve shortening flow of the arc c, all simple, at geometrically growing times"""
    M = len(c); out = [c]; q = resample_open(c, max(M, 160)); t, T = 0.0, 1e-5
    chord = np.linalg.norm(c[-1] - c[0])
    for _ in range(n):
        while t < T:
            d = np.linalg.norm(np.diff(q, axis=0), axis=1); h = d.mean(); dt = min(T - t, 0.5 * h * h * 20)
            a = dt / h ** 2; k = len(q) - 2
            ab = np.zeros((2, k)); ab[1] = 1 + 2 * a; ab[0, 1:] = -a
            b = q[1:-1].copy(); b[0] += a * q[0]; b[-1] += a * q[-1]
            p = q.copy(); p[1:-1] = solveh_banded(ab, b); q = resample_open(p, len(q)); t += dt
        if not simple(q):
            return out
        out.append(resample_open(q, M))
        if np.linalg.norm(np.diff(q, axis=0), axis=1).sum() < 1.002 * chord:
            break
        T *= 1.25
    return out


def path(o, r):
    """a list of simple arcs from o to r, close to each other, or None"""
    A, B = flow(o), flow(r); n = max(len(A), len(B))
    for j in range(n):
        a, b = A[min(j, len(A) - 1)], B[min(j, len(B) - 1)]
        mid = [(1 - t) * a + t * b for t in np.linspace(0, 1, 61)]
        if all(simple(m) for m in mid):
            return A[:j] + mid + B[:j][::-1]
    return None


def embed(rec):
    """returns (number of moves that were changed, list of moves for which no path was found)"""
    done, bad, i = 0, [], 0
    key = lambda r: (r['meta'][0][0], r['meta'][2][0])
    while i < len(rec):
        if rec[i]['tint'] is None or rec[i]['hl'] is None or rec[i]['rings']:
            i += 1; continue
        j = i
        while j < len(rec) and rec[j]['tint'] is not None and key(rec[j]) == key(rec[i]):
            j += 1
        seg = rec[i:j]; i = j
        P0 = seg[0]['P'].astype(float); k = int(np.unpackbits(seg[0]['hl'], count=len(P0)).sum())
        if 'middle' in key(seg[0])[0] or any(len(r['P']) != len(P0) for r in seg):
            continue
        arc = lambda r: r['P'][:k + 1].astype(float)
        if all(simple(arc(r)) for r in seg):
            continue
        o, r_ = arc(seg[0]), arc(seg[-1]); 
        D = r_ - o; w = path(o, clean(r_))
        if w is None:
            bad.append(key(seg[0])); continue
        s = np.r_[0, np.cumsum([np.abs(b - a).max() for a, b in zip(w, w[1:])])]; s /= s[-1]
        for r in seg:
            t = float(np.clip(((arc(r) - o) * D).sum() / (D * D).sum(), 0, 1))
            m = min(np.searchsorted(s, t, side='right') - 1, len(w) - 2); u = (t - s[m]) / max(s[m + 1] - s[m], 1e-12)
            q = (1 - u) * w[m] + u * w[m + 1]
            if not simple(q):
                q = w[m if u < 0.5 else m + 1]
            r['P'] = r['P'].copy(); r['P'][:k] = q[:-1]
            if not simple(arc(r)):
                r['P'][:k] = min((x for x in w if simple(x.astype(np.float32).astype(float))), key=lambda x: np.abs(x - q).max())[:-1]
        assert all(simple(arc(r)) for r in seg); done += 1
    return done, bad


if __name__ == '__main__':
    for f in ([f'{sys.argv[1]}/part_{int(k):02d}.pkl' for k in sys.argv[2:]] or sorted(glob.glob(sys.argv[1] + '/part_*.pkl'))):
        rec = pickle.load(open(f, 'rb')); d, b = embed(rec)
        if d:
            pickle.dump(rec, open(f + '.tmp', 'wb'), protocol=5); os.replace(f + '.tmp', f)
        print(os.path.basename(f), 'changed', d, 'not possible', b, flush=True)
