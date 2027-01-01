"""swapfill.py: in a 4-move that changes two crossings in place (two disks), the coloured pieces of the two strands go through the whole
disks and end just outside of them.  (Before: the colour ended 2.4 SP beyond the crossings, and a disk is at least 38 px, so in a wide view
the colour stopped inside the disk.)  A point is put on the curve where the colour ends; all frames of the scene have the same curve."""
import numpy as np
un = lambda r, k, n: np.unpackbits(r[k], count=n).astype(bool)
def run(m):
    n = len(m); a = np.flatnonzero(m & ~np.roll(m, 1)); assert len(a) == 1, len(a); a = int(a[0]); return a, a + int(m.sum())
def reach(T, margin=9.0, far=150.0):
    """T: the frames of the scene (they have 'marks' and 'hl2').  Returns the lengths (px) by which the four ends were moved, and the
    distance (px) from the centre of the nearest disk at which the colour ends"""
    r0 = T[0]; P = r0['P'].astype(float); n = len(P); assert all(t['P'].shape == r0['P'].shape and np.abs(t['P'].astype(float) - P).max() < 1e-9 for t in T), 'the curve changes in the scene'
    C = np.array([m[0] for m in r0['marks']], float); s = float(r0['s']); need = max((1.25 * min(max(m[1] * t['s'], 38.0), 62.0) + margin) / t['s'] for t in T for m in t['marks'])
    dist = lambda p: float(np.linalg.norm(C - p, axis=1).min()); h = un(r0, 'hl', n); b = un(r0, 'hl2', n); ends = []; moved = []
    for own, other in ((h & ~b, b), (b, h & ~b)):
        a0, a1 = run(own)
        for sg in (-1, 1):                                           # the coloured segments run from the point a0 to the point a1
            j = a1 if sg > 0 else a0; q = P[j % n]; way = 0.0; hit = None
            while way * s < far:
                k = j + sg; p = P[k % n]
                if other[k % n] or other[(k - 1) % n if sg > 0 else k % n]: break
                if dist(p) >= need:                                  # the point of the segment from q to p at which the disks end
                    lo, hi = 0.0, 1.0
                    for _ in range(40):
                        mid = (lo + hi) / 2; lo, hi = (mid, hi) if dist(q + mid * (p - q)) < need else (lo, mid)
                    hit = hi; way += hit * np.linalg.norm(p - q); break
                way += np.linalg.norm(p - q); j = k; q = p
            if dist(P[(a1 if sg > 0 else a0) % n]) >= need: hit = None; j = a1 if sg > 0 else a0; way = 0.0
            # the end: the old point j (hit None, or the new point would be very close to an old one), or a new point on the segment
            if hit is None or hit < 0.03: ends.append(('old', j % n))
            elif hit > 0.97: ends.append(('old', (j + sg) % n))
            else: ends.append(('new', j % n, hit) if sg > 0 else ('new', (j - 1) % n, 1 - hit))
            moved.append(way * s)
    new = sorted({e[1:] for e in ends if e[0] == 'new'})           # (segment, share): the new points, in the order of the curve
    pos = lambda i: i + sum(1 for g, _ in new if g < i)              # the new index of an old point
    npos = lambda g, t: pos(g) + 1 + sum(1 for g2, t2 in new if g2 == g and t2 < t)
    idx = [pos(e[1]) if e[0] == 'old' else npos(e[1], e[2]) for e in ends]; N = n + len(new)
    for r in T:
        P_ = r['P']; arr = {k: r[k] for k in ('z', 'z2') if r.get(k) is not None}; msk = {k: un(r, k, n) for k in ('cut', 'glow') if r.get(k) is not None}
        for g, t in reversed(new):
            j = (g + 1) % n; at = g + 1
            P_ = np.insert(P_, at, ((1 - t) * r['P'][g].astype(float) + t * r['P'][j].astype(float)).astype(P_.dtype), axis=0)
            for k in arr: arr[k] = np.insert(arr[k], at, (1 - t) * float(r[k][g]) + t * float(r[k][j]))
            for k in msk: msk[k] = np.insert(msk[k], at, msk[k][g] if at < len(msk[k]) else msk[k][g])
        # several new points on one segment were put in from the last to the first, each right after the point g: their order is right
        red = np.zeros(N, bool); blue = np.zeros(N, bool)
        for m, (lo, hi) in ((red, idx[0:2]), (blue, idx[2:4])):
            m[[(lo + x) % N for x in range((hi - lo) % N)]] = True
        assert not (red & blue).any(), 'the two coloured pieces meet'
        r['P'] = P_; r.update(arr); r['hl'] = np.packbits(red | blue); r['hl2'] = np.packbits(blue)
        for k in msk: r[k] = np.packbits(msk[k])
    return moved, need * s
