"""dub.py: the shortest course between two points with given directions that nowhere turns more tightly than a circle of radius r
(arcs of this circle and a straight piece; Dubins)."""
import numpy as np
def dubins(p0, t0, p1, t1, r, step):
    """Returns (points from p0 to p1, total turning in degrees) or None.  r and step in the units of the points"""
    D = p1 - p0; d = np.linalg.norm(D) / r; th = np.arctan2(D[1], D[0]); al = (np.arctan2(t0[1], t0[0]) - th) % (2 * np.pi); be = (np.arctan2(t1[1], t1[0]) - th) % (2 * np.pi)
    m2 = lambda x: x % (2 * np.pi); sa, sb, ca, cb, cab = np.sin(al), np.sin(be), np.cos(al), np.cos(be), np.cos(al - be); out = []
    q = 2 + d * d - 2 * cab + 2 * d * (sa - sb)
    if q >= 0: w = np.arctan2(cb - ca, d + sa - sb); out.append(('LSL', m2(-al + w), np.sqrt(q), m2(be - w)))
    q = 2 + d * d - 2 * cab + 2 * d * (sb - sa)
    if q >= 0: w = np.arctan2(ca - cb, d - sa + sb); out.append(('RSR', m2(al - w), np.sqrt(q), m2(-be + w)))
    q = -2 + d * d + 2 * cab + 2 * d * (sa + sb)
    if q >= 0: p_ = np.sqrt(q); w = np.arctan2(-ca - cb, d + sa + sb) - np.arctan2(-2.0, p_); out.append(('LSR', m2(-al + w), p_, m2(-m2(be) + w)))
    q = d * d - 2 + 2 * cab - 2 * d * (sa + sb)
    if q >= 0: p_ = np.sqrt(q); w = np.arctan2(ca + cb, d - sa - sb) - np.arctan2(2.0, p_); out.append(('RSL', m2(al - w), p_, m2(be - w)))
    best = None
    for typ, a_, b_, c_ in out:
        if a_ + c_ > np.radians(300): continue
        pts = [np.array(p0, float)]; h = np.arctan2(t0[1], t0[0]); x = np.array(p0, float)
        for ch, ln in zip(typ, (a_, b_, c_)):
            n_ = max(1, int(np.ceil(ln * r / step)))
            for _ in range(n_):
                ds = ln * r / n_
                if ch == 'S': x = x + ds * np.array([np.cos(h), np.sin(h)])
                else:
                    sg = 1.0 if ch == 'L' else -1.0; dh = sg * ds / r; x = x + 2 * r * np.sin(abs(dh) / 2) * np.array([np.cos(h + dh / 2), np.sin(h + dh / 2)]); h += dh
                pts.append(x.copy())
        if np.linalg.norm(pts[-1] - p1) > 1e-6 * r + 1e-12: continue
        tot = (a_ + b_ + c_) * r
        if best is None or tot < best[0]: best = (tot, np.array(pts), float(np.degrees(a_ + c_)))
    return None if best is None else best[1:]
