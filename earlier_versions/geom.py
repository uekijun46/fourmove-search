"""Planar geometry of a knot diagram that moves continuously.

State: a closed polyline P (N x 2, math coordinates, y up) and heights z (N,).
The diagram is read off the geometry: transversal self-intersections of the
projection are crossings, the higher strand is over.
"""
import math
import numpy as np
from record import canon, isomorphism


# ---------------------------------------------------------------- basics
def seglens(P):
    return np.linalg.norm(np.roll(P, -1, axis=0) - P, axis=1)


def cumlen(P):
    L = seglens(P)
    return np.concatenate([[0.0], np.cumsum(L)]), L


def resample(P, z, spacing):
    """uniform resampling of the closed polyline; z interpolated."""
    S, L = cumlen(P)
    total = S[-1]
    m = max(12, int(round(total / spacing)))
    t = np.linspace(0, total, m, endpoint=False)
    Pc = np.vstack([P, P[:1]])
    zc = np.concatenate([z, z[:1]])
    x = np.interp(t, S, Pc[:, 0]); y = np.interp(t, S, Pc[:, 1]); zz = np.interp(t, S, zc)
    return np.stack([x, y], 1), zz


# ---------------------------------------------------------------- crossings
def intersections(P):
    """all transversal intersections of non-adjacent segments.
    returns arrays i, ti, j, tj (i < j) with segment i at parameter ti."""
    N = len(P)
    A = P; B = np.roll(P, -1, axis=0); D = B - A
    # bounding-box prefilter
    lo = np.minimum(A, B); hi = np.maximum(A, B)
    ox = (lo[:, None, 0] <= hi[None, :, 0]) & (lo[None, :, 0] <= hi[:, None, 0])
    oy = (lo[:, None, 1] <= hi[None, :, 1]) & (lo[None, :, 1] <= hi[:, None, 1])
    I, J = np.nonzero(np.triu(ox & oy, 2))
    keep = ~((I == 0) & (J == N - 1))
    I, J = I[keep], J[keep]
    if len(I) == 0:
        return I, np.zeros(0), J, np.zeros(0)
    d1, d2 = D[I], D[J]
    r = A[J] - A[I]
    den = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    ok = np.abs(den) > 1e-14
    t = np.where(ok, (r[:, 0] * d2[:, 1] - r[:, 1] * d2[:, 0]) / np.where(ok, den, 1), -1)
    u = np.where(ok, (r[:, 0] * d1[:, 1] - r[:, 1] * d1[:, 0]) / np.where(ok, den, 1), -1)
    m = ok & (t >= 0) & (t < 1) & (u >= 0) & (u < 1)
    return I[m], t[m], J[m], u[m]


def extract(P, z):
    """Read the diagram off the geometry (over/under from heights)."""
    I, T, J, U = intersections(P)
    zc = np.concatenate([z, z[:1]])
    over_i = [(zc[i] * (1 - t) + zc[i + 1] * t) > (zc[j] * (1 - u) + zc[j + 1] * u) for i, t, j, u in zip(I, T, J, U)]
    return build_diagram(P, I, T, J, U, over_i)


def extract_track(P, prev):
    """Read the diagram, taking over/under from the matching crossings of `prev`
    (same point indexing); passes are matched by normalised arclength."""
    I, T, J, U = intersections(P)
    if len(I) != prev['n']:
        return None
    S, L = cumlen(P); tot = S[-1]
    pc = {}
    for s_, c, kind, seg, t in prev['passes']:
        pc.setdefault(c, {})[kind] = s_ / prev['total']
    def cd(a, b):
        d = abs(a - b) % 1.0
        return min(d, 1 - d)
    used = set(); over_i = []
    for i, t, j, u in zip(I, T, J, U):
        si = (S[i] + t * L[i]) / tot; sj = (S[j] + u * L[j]) / tot
        best = None
        for c, d_ in pc.items():
            if c in used:
                continue
            c1 = cd(si, d_['over']) + cd(sj, d_['under'])
            c2 = cd(si, d_['under']) + cd(sj, d_['over'])
            cost, oi = (c1, True) if c1 <= c2 else (c2, False)
            if best is None or cost < best[0]:
                best = (cost, c, oi)
        if best is None or best[0] > 0.05:
            return None
        used.add(best[1]); over_i.append(best[2])
    return build_diagram(P, I, T, J, U, over_i)


def build_diagram(P, I, T, J, U, over_i):
    S, L = cumlen(P)
    passes = []
    for c, (i, t, j, u, oi) in enumerate(zip(I, T, J, U, over_i)):
        passes.append((S[i] + t * L[i], c, 'over' if oi else 'under', i, t))
        passes.append((S[j] + u * L[j], c, 'under' if oi else 'over', j, u))
    passes.sort()
    n = len(I)
    D = np.roll(P, -1, axis=0) - P
    tang = {}
    for s, c, kind, i, t in passes:
        tang[(c, kind)] = D[i] / np.linalg.norm(D[i])
    slot_in, slot_out = {}, {}
    for c in range(n):
        u = tang[(c, 'under')]; o = tang[(c, 'over')]
        d0 = -u
        a = math.atan2(d0[0] * o[1] - d0[1] * o[0], d0 @ o) % (2 * math.pi)
        b = (a + math.pi) % (2 * math.pi)
        slot_in[(c, 'under')], slot_out[(c, 'under')] = 0, 2
        if a < b:   # +o comes first counterclockwise after -u
            slot_out[(c, 'over')], slot_in[(c, 'over')] = 1, 3
        else:
            slot_in[(c, 'over')], slot_out[(c, 'over')] = 1, 3
    adj = {}
    m = len(passes)
    for k in range(m):
        s1, c1, k1, _, _ = passes[k]
        s2, c2, k2, _, _ = passes[(k + 1) % m]
        a = (c1, slot_out[(c1, k1)]); b = (c2, slot_in[(c2, k2)])
        adj[a] = b; adj[b] = a
    return dict(n=n, adj=adj, passes=passes, total=S[-1], slot_in=slot_in, slot_out=slot_out)


def zprofile(P, passes, total, amp=1.0, frac=0.38):
    """smooth height function with a bump at each pass (+ over, - under)."""
    S, L = cumlen(P)
    s = S[:-1]
    z = np.zeros(len(P))
    ss = [p[0] for p in passes]
    m = len(passes)
    for k, (sp, c, kind, i, t) in enumerate(passes):
        dprev = (sp - ss[k - 1]) % total if m > 1 else total
        dnext = (ss[(k + 1) % m] - sp) % total if m > 1 else total
        w = max(frac * min(dprev, dnext), 1e-4)
        d = (s - sp + total / 2) % total - total / 2
        z += (amp if kind == 'over' else -amp) * np.exp(-(d / w) ** 2)
    return z


def code(ex):
    return canon(ex['n'], ex['adj']) if ex['n'] else ()


# ---------------------------------------------------------------- relaxation
def relax(P, z, steps=40, spacing=None, alpha=0.12, rep=None, check_every=4, log=None, tension=0.12):
    """planar isotopy that smooths the curve and spreads strands apart, keeping the diagram.
    returns list of (P, z) states (for animation) and the final state."""
    ex0 = extract(P, z)
    c0 = code(ex0)
    if spacing is None:
        spacing = np.mean(seglens(P))
    if rep is None:
        rep = 4.0 * spacing
    states = []
    N = len(P)
    cur, curz = P.copy(), zprofile(P, ex0['passes'], ex0['total'])
    exprev = ex0
    a = alpha
    k = 0
    while k < steps:
        trial = cur.copy()
        # cap the motion of each point by a fraction of its distance to other strands
        from scipy.spatial import cKDTree as _KD
        _dd, _jj = _KD(cur).query(cur, k=min(16, len(cur)))
        _ii = np.arange(len(cur))[:, None]
        _sep = np.abs(_jj - _ii); _sep = np.minimum(_sep, len(cur) - _sep)
        _dd = np.where(_sep > 3, _dd, np.inf).min(1)
        _cap = 0.25 * np.minimum(_dd, 4 * spacing)
        start_pts = cur.copy()
        for _ in range(check_every):
            lap = np.roll(trial, 1, 0) + np.roll(trial, -1, 0) - 2 * trial
            # repulsion between non-neighbouring points (KD-tree pairs)
            from scipy.spatial import cKDTree
            pr = cKDTree(trial).query_pairs(rep, output_type='ndarray')
            force = np.zeros_like(trial)
            if len(pr):
                i_, j_ = pr[:, 0], pr[:, 1]
                sep = np.abs(i_ - j_); sep = np.minimum(sep, len(trial) - sep)
                dv = trial[i_] - trial[j_]
                dist = np.linalg.norm(dv, axis=1) + 1e-12
                ok = (sep > 6) & (dist > 0.08 * spacing)
                f = np.where(ok, (rep - dist) / dist, 0.0)[:, None] * dv
                np.add.at(force, i_, f); np.add.at(force, j_, -f)
            fn = np.linalg.norm(force, axis=1, keepdims=True)
            force = force / np.maximum(1.0, fn / (0.5 * spacing))
            # Taubin (non-shrinking) smoothing + repulsion
            trial = trial + 0.5 * a * lap
            lap2 = np.roll(trial, 1, 0) + np.roll(trial, -1, 0) - 2 * trial
            trial = trial - 0.52 * a * lap2
            trial = trial + 0.6 * a * force + tension * a * lap
            dsp = trial - start_pts
            nrm = np.linalg.norm(dsp, axis=1)
            sc = np.minimum(1.0, _cap / np.maximum(nrm, 1e-15))
            trial = start_pts + dsp * sc[:, None]
        ex = extract_track(trial, exprev)
        rr = refine(trial, ex, spacing) if (ex is not None and code(ex) == c0) else None
        if rr is not None and code(rr[2]) == c0 and code(extract(rr[0], rr[1])) == c0:
            cur, curz, exprev = rr
            N = len(cur)
            states.append((cur.copy(), curz.copy()))
            k += check_every
            a = min(alpha, a * 1.25)
            fails = 0
        else:
            a *= 0.5
            fails = locals().get('fails', 0) + 1
            if a < 0.004:
                break
    rr = refine(cur, exprev, spacing)
    if rr is not None and code(extract(rr[0], rr[1])) == c0:
        cur, curz = rr[0], rr[1]
        states.append((cur.copy(), curz.copy()))
    return states, (cur, curz)


def refine(P, ex, spacing, frac=0.38):
    """adaptive resampling: uniform at `spacing`, denser around each pass so that the
    height bumps are well sampled. Returns (P2, z2, ex2) with heights consistent
    with the diagram of `ex` (tracked)."""
    S, L = cumlen(P)
    total = S[-1]
    passes = ex['passes']
    ss = np.array([p[0] for p in passes])
    m = len(ss)
    base = list(np.arange(0, total, spacing))
    extra = []
    for k in range(m):
        dprev = (ss[k] - ss[k - 1]) % total if m > 1 else total
        dnext = (ss[(k + 1) % m] - ss[k]) % total if m > 1 else total
        w = max(frac * min(dprev, dnext), 1e-5)
        step = min(w / 2.5, spacing / 2)
        for j in range(-4, 5):
            extra.append((ss[k] + j * step) % total)
    t = np.array(sorted(set(np.round(np.concatenate([base, extra]), 10))))
    # merge points that are too close
    keep = [t[0]]
    for x in t[1:]:
        if x - keep[-1] > 1e-6:
            keep.append(x)
    t = np.array(keep)
    Pc = np.vstack([P, P[:1]])
    P2 = np.stack([np.interp(t, S, Pc[:, 0]), np.interp(t, S, Pc[:, 1])], 1)
    ex2 = extract_track_by_position(P2, P, ex)
    if ex2 is None:
        return None
    z2 = zprofile(P2, ex2['passes'], ex2['total'], frac=frac)
    return P2, z2, ex2


def extract_track_by_position(P2, P, ex):
    """diagram of P2 (a resampling of P along its arclength) with over/under taken from ex,
    matching passes by normalised arclength."""
    I, T, J, U = intersections(P2)
    if len(I) != ex['n']:
        return None
    S2, L2 = cumlen(P2); tot2 = S2[-1]; tot = ex['total']
    prev = {}
    for s_, c, kind, seg, t in ex['passes']:
        prev.setdefault(c, {})[kind] = s_ / tot
    def cd(a, b):
        d = abs(a - b) % 1.0
        return min(d, 1 - d)
    over_i = []
    used = set()
    for i, t, j, u in zip(I, T, J, U):
        si = (S2[i] + t * L2[i]) / tot2; sj = (S2[j] + u * L2[j]) / tot2
        best = None
        for c, d_ in prev.items():
            if c in used:
                continue
            c1 = cd(si, d_['over']) + cd(sj, d_['under'])
            c2 = cd(si, d_['under']) + cd(sj, d_['over'])
            cost, oi = (c1, True) if c1 <= c2 else (c2, False)
            if best is None or cost < best[0]:
                best = (cost, c, oi)
        if best is None or best[0] > 0.02:
            return None
        used.add(best[1]); over_i.append(best[2])
    return build_diagram(P2, I, T, J, U, over_i)
