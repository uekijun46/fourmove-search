"""facesig.py: a picture of a diagram in the plane, up to motions of the plane: the diagram on the sphere together with its outer face.

sig(P, z): the least code of the diagram over its symmetries, with the darts of the outer face marked.  Two pictures of the same diagram
are joined by a motion of the plane exactly if these agree.  (The crossings on the face are not enough: in the closure of a 2-braid the
face inside and the face outside have the same crossings.)"""
import numpy as np, cv2
from collections import Counter
from scipy import ndimage
from geom import extract, cumlen
from record import _bfs_code


def _faces(n, adj):
    """the faces as sets of darts: the orbits of  (c, j) -> the dart after adj[(c, j)], turning to one side"""
    seen = {}; F = []
    for c in range(n):
        for j in range(4):
            if (c, j) in seen: continue
            f = []; d = (c, j)
            while d not in seen:
                seen[d] = len(F); f.append(d); e = adj[d]; d = (e[0], (e[1] - 1) % 4)
            F.append(frozenset(f))
    return F, seen


def _edges(P, ex):
    """for every edge of the curve (from one pass to the next): its middle point, its dart at the start and its dart at the end"""
    ps = sorted(ex['passes'], key=lambda p: p[0]); m = len(ps); adj = ex['adj']; S = cumlen(P)[0]; tot = ex['total']; Q = np.vstack([P, P[:1]])
    slots = lambda p: (0, 2) if p[2] == 'under' else (1, 3)
    def at(s):
        s %= tot; i = min(int(np.searchsorted(S, s, 'right')) - 1, len(P) - 1); t = (s - S[i]) / max(S[i + 1] - S[i], 1e-12); return (1 - t) * Q[i] + t * Q[i + 1]
    for o0 in slots(ps[0]):
        out = []; o = o0; ok = True
        for k in range(m):
            nx = ps[(k + 1) % m]; e = adj[(ps[k][1], o)]
            if e[0] != nx[1] or e[1] not in slots(nx): ok = False; break
            s0, s1 = ps[k][0], nx[0]; ln = (s1 - s0) % tot or tot; out.append(([at(s0 + f * ln) for f in (0.3, 0.5, 0.7)], (ps[k][1], o), e)); o = (e[1] + 2) % 4
        if ok and o == o0: return out
    raise AssertionError('the passes do not fit the diagram')


def _regions(P, scale=1400, pad=200):
    lo, hi = P.min(0), P.max(0); sc = scale / (hi - lo).max(); pix = lambda X: ((np.asarray(X) - lo) * sc + pad).astype(np.int32); unpix = lambda c_: (np.asarray(c_, float) - pad) / sc + lo
    shp = tuple((np.ceil((hi - lo) * sc).astype(int) + 2 * pad + 1)[::-1]); im = np.zeros(shp, np.uint8); cv2.polylines(im, [pix(np.vstack([P, P[:1]])).reshape(-1, 1, 2)], True, 255, 1)
    lab, nl = ndimage.label(im == 0); return lab, nl, pix, unpix, shp


def _face_at(region, E, F, seen, pix):
    """the face of the diagram that the region of the picture is: the face on which most of the edges along the region lie"""
    d = ndimage.binary_dilation(region, iterations=4); cnt = Counter(); n = 0
    for mids, a, b in E:
        if any(d[pix(x)[1], pix(x)[0]] for x in mids): n += 1; cnt[seen[a]] += 1; cnt[seen[(b[0], b[1])]] += 0; cnt[seen[_rev(b)]] += 1
    if not cnt: return None
    f, c = cnt.most_common(1)[0]; return f if c == n else None


_rev = lambda b: b                                                  # (the dart at the end of an edge lies on the face on the other side)


def _mark(ex, darts):
    n, adj = ex['n'], ex['adj']; best = None
    for s in range(n):
        for r in (0, 2):
            c, o, rot = _bfs_code(n, adj, s, r); num = {x: i for i, x in enumerate(o)}; v = (c, tuple(sorted((num[d[0]], (d[1] - rot[d[0]]) % 4) for d in darts)))
            if best is None or v < best: best = v
    return best


def sig(P, z):
    P = np.asarray(P, float); z = np.asarray(z, float); ex = extract(P, z); F, seen = _faces(ex['n'], ex['adj']); E = _edges(P, ex); lab, nl, pix, unpix, shp = _regions(P)
    f = _face_at(lab == lab[0, 0], E, F, seen, pix); assert f is not None, 'the outer face was not found'
    return _mark(ex, F[f])


def face_of(P, z, want):
    """the regions of the picture that, as the outer face, would give the signature want: (labels image, their numbers, pix, unpix, shape)"""
    P = np.asarray(P, float); z = np.asarray(z, float); ex = extract(P, z); F, seen = _faces(ex['n'], ex['adj']); E = _edges(P, ex); lab, nl, pix, unpix, shp = _regions(P); found = []
    for k in range(1, nl + 1):
        m = lab == k
        if m.sum() < 30: continue
        f = _face_at(m, E, F, seen, pix)
        if f is not None and _mark(ex, F[f]) == want: found.append(k)
    return lab, found, pix, unpix, shp


def symmetries(P, z):
    ex = extract(np.asarray(P, float), np.asarray(z, float)); n, adj = ex['n'], ex['adj']; c0 = _bfs_code(n, adj, 0, 0)[0]
    return sum(_bfs_code(n, adj, s, r)[0] == c0 for s in range(n) for r in (0, 2))


def wall_for(Pb, Pw, zw, want, tol=0.004):
    """Pw: a picture in which an arc was laid on the wrong side of the diagram (Pb: the picture before, same coordinates, the same curve
    except for the arc).  Returns a line from the rest of the picture to infinity such that an arc that does not cross it is laid on the
    side that gives the outer face of the signature want.

    The rest (the picture without the arc) has one unbounded face.  With a line from a point w of the rest to infinity, the arc is laid in
    what is left of this face in only one way, and infinity lies then in the face of the new picture that touches w.  So w is taken on
    the face of the wrong picture that should be the outer one."""
    from scipy.spatial import cKDTree
    from skimage.graph import MCP_Geometric
    Pw = np.asarray(Pw, float); Pb = np.asarray(Pb, float); n = len(Pw); nb = len(Pb); seg = Pb[(np.arange(nb) + 1) % nb] - Pb; fr = (np.arange(12) + 0.5) / 12
    on = cKDTree((Pb[:, None, :] + fr[None, :, None] * seg[:, None, :]).reshape(-1, 2)).query(Pw)[0] < tol
    s0 = next(i for i in range(n) if on[i] and not on[(i + 1) % n]); runs_ = []; cur = []
    for t in [(s0 + 1 + t) % n for t in range(n)]:
        if not on[t]: cur.append(t)
        elif cur: runs_.append(cur); cur = []
    if cur: runs_.append(cur)
    merged = [runs_[0]]
    for r_ in runs_[1:]:
        gap = (r_[0] - merged[-1][-1] - 1) % n
        if gap <= 8: merged[-1] = merged[-1] + [(merged[-1][-1] + 1 + t) % n for t in range(gap)] + r_
        else: merged.append(r_)
    idx = max(merged, key=len); ro = Pw[[(idx[-1] + 1 + t) % n for t in range(n - len(idx))]]
    rest_pts = np.vstack([ro[i][None] + (ro[i + 1] - ro[i])[None] * (np.arange(6) / 6.0)[:, None] for i in range(len(ro) - 1)] + [ro[-1:]])
    lab, found, pix, unpix, shp = face_of(Pw, zw, want); assert len(found) == 1, 'the face that should be the outer one: %d faces fit' % len(found)
    im2 = np.zeros(shp, np.uint8); rp = pix(rest_pts); im2[rp[:, 1], rp[:, 0]] = 255; im2 = ndimage.binary_dilation(im2 > 0, iterations=1)
    lab2, _ = ndimage.label(~im2); outer_R = lab2 == lab2[0, 0]; inner = (lab == found[0]) & outer_R; assert inner.any(), 'that face is not in the unbounded face of the rest'
    m = MCP_Geometric(np.where(outer_R, 1.0, np.inf)); border = [(0, x_) for x_ in range(0, shp[1], 4)] + [(shp[0] - 1, x_) for x_ in range(0, shp[1], 4)] + [(y_, 0) for y_ in range(0, shp[0], 4)] + [(y_, shp[1] - 1) for y_ in range(0, shp[0], 4)]
    cum, _ = m.find_costs(border); cc = np.where(inner, cum, np.inf); p0 = np.unravel_index(np.argmin(cc), cc.shape); assert np.isfinite(cc[p0]), 'no way from that face to infinity beside the rest'
    path = np.array(m.traceback(p0))[::-1][:, ::-1]; q0 = unpix(path[0]); w = rest_pts[cKDTree(rest_pts).query(q0)[1]]; out_ = unpix(path[::6]); c = Pw.mean(0)
    far = out_[-1] + (out_[-1] - c) / np.linalg.norm(out_[-1] - c) * 3 * np.ptp(Pw, axis=0).max()
    return np.vstack([w, out_, far])
