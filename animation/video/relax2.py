"""Planar isotopy that tidies a diagram geometry without changing the diagram.

Forces: Taubin smoothing, repulsion between strands (arclength-separated points),
repulsion of crossing points from third strands, a torque that turns every crossing
toward a right angle, and optional 'balloons' that push strands out of a disk.
A batch of iterations is accepted only if the diagram read off the geometry is unchanged.
"""
import math
import numpy as np
from scipy.spatial import cKDTree
from geom import extract, extract_track, refine, code, cumlen, zprofile, resample, extract_track_by_position


def cyc(a, b, tot):
    d = np.abs(a - b) % tot
    return np.minimum(d, tot - d)


def scyc(a, b, tot):
    """signed cyclic difference a - b in (-tot/2, tot/2]."""
    return (a - b + tot / 2) % tot - tot / 2


def perp(v):
    return np.stack([-v[..., 1], v[..., 0]], -1)


def forces(T, s, tot, ex, sp, rep, xrep, ang_k, balloons, win, xx=4.5, xlong=0.0, xlong_r=20.0, grav=0.0):
    N = len(T)
    F = np.zeros_like(T)
    # strand-strand repulsion
    pr = cKDTree(T).query_pairs(rep * sp, output_type='ndarray')
    if len(pr):
        i, j = pr[:, 0], pr[:, 1]
        sep_ = cyc(s[i], s[j], tot)
        ok = sep_ > np.maximum(1.6 * np.linalg.norm(T[i] - T[j], axis=1), 0.5 * sp)
        if ex['passes']:
            ps = np.array([p[0] for p in ex['passes']]); pc = np.array([p[1] for p in ex['passes']])
            o = np.argsort(ps); ps = ps[o]; pc = pc[o]
            k_ = np.searchsorted(ps, s) % len(ps); km = (k_ - 1) % len(ps)
            d1 = cyc(s, ps[k_], tot); d2 = cyc(s, ps[km], tot)
            nc = np.where(d1 < d2, pc[k_], pc[km]); nd = np.minimum(d1, d2)
            near = nd < (rep + 1.0) * sp
            # crossing points (from the passes) and whether each crossing is isolated
            Dd = np.roll(T, -1, axis=0) - T
            Xc = {}
            for sp_, c, kind, seg, t in ex['passes']:
                if kind == 'over':
                    Xc[c] = T[seg] + t * Dd[seg]
            iso = np.zeros(max(Xc) + 1 if Xc else 1, bool)
            if len(Xc) > 1:
                ks = list(Xc); XX = np.array([Xc[c] for c in ks])
                dd_, _ = cKDTree(XX).query(XX, k=2)
                for c, d_ in zip(ks, dd_[:, 1]):
                    iso[c] = d_ > 2 * rep * sp
            elif len(Xc) == 1:
                iso[list(Xc)[0]] = True
            ok &= ~((nc[i] == nc[j]) & near[i] & near[j] & iso[nc[i]])
        i, j = i[ok], j[ok]
        dv = T[i] - T[j]
        d = np.linalg.norm(dv, axis=1) + 1e-12
        good = d > 0.05 * sp
        f = np.where(good, (rep * sp - d) / d, 0.0)[:, None] * dv
        np.add.at(F, i, f); np.add.at(F, j, -f)
    D = np.roll(T, -1, axis=0) - T
    passes = ex['passes']
    byc = {}
    for sp_, c, kind, seg, t in passes:
        byc.setdefault(c, {})[kind] = (sp_, seg, t)
    G = np.zeros_like(T)
    tree = cKDTree(T)
    ell = 2.5 * sp
    def spread(s0, vec, out, el=ell):
        sig = scyc(s, s0, tot)
        m = np.abs(sig) < 3 * el
        out[m] += np.exp(-(sig[m] / el) ** 2)[:, None] * vec[None, :]
    Xs = {}
    for c, d_ in byc.items():
        if 'over' not in d_ or 'under' not in d_:
            continue
        (so, io, to), (su, iu, tu) = d_['over'], d_['under']
        ta = D[io] / max(np.linalg.norm(D[io]), 1e-15)
        tb = D[iu] / max(np.linalg.norm(D[iu]), 1e-15)
        # torque toward a right angle
        phi = math.atan2(tb[0] * ta[1] - tb[1] * ta[0], tb @ ta)
        if phi > math.pi / 2:
            phi -= math.pi
        elif phi <= -math.pi / 2:
            phi += math.pi
        e = (math.pi / 2 if phi > 0 else -math.pi / 2) - phi
        for s0, tt, sgn in ((so, ta, 1.0), (su, tb, -1.0)):
            sig = scyc(s, s0, tot)
            m = np.abs(sig) < 3.5 * ell
            if not m.any():
                continue
            w = sig[m] * np.exp(-(sig[m] / ell) ** 2)
            G[m] += (sgn * 0.5 * ang_k * e) * w[:, None] * perp(tt)[None, :]
        # crossing point repels third strands
        X = T[io] + to * D[io]
        Xs[c] = (X, so, su)
        idx = np.array(tree.query_ball_point(X, xrep * sp), int)
        if len(idx):
            far = (cyc(s[idx], so, tot) > win * sp) & (cyc(s[idx], su, tot) > win * sp)
            idx = idx[far]
            if len(idx):
                dv = T[idx] - X
                d = np.linalg.norm(dv, axis=1) + 1e-12
                f = (2.0 * (xrep * sp - d) / d)[:, None] * dv
                F[idx] += f
                r = -f.sum(0) / 2.0
                spread(so, r * 0.4, F); spread(su, r * 0.4, F)
    # crossings repel each other
    cs = list(Xs)
    if len(cs) > 1 and xlong > 0:
        XX = np.array([Xs[c][0] for c in cs])
        for a, b in cKDTree(XX).query_pairs(xlong_r * sp):
            dv = XX[a] - XX[b]
            d = np.linalg.norm(dv) + 1e-12
            f = xlong * sp * sp * (1.0 / d - 1.0 / (xlong_r * sp)) / d * dv
            for cc, sg in ((cs[a], 1.0), (cs[b], -1.0)):
                spread(Xs[cc][1], sg * 0.5 * f, F, 3 * ell); spread(Xs[cc][2], sg * 0.5 * f, F, 3 * ell)
    if len(cs) > 1:
        XX = np.array([Xs[c][0] for c in cs])
        for a, b in cKDTree(XX).query_pairs(xx * sp):
            dv = XX[a] - XX[b]
            d = np.linalg.norm(dv) + 1e-12
            f = 1.5 * (xx * sp - d) / d * dv
            for cc, sg in ((cs[a], 1.0), (cs[b], -1.0)):
                spread(Xs[cc][1], sg * 0.5 * f, F); spread(Xs[cc][2], sg * 0.5 * f, F)
    if grav > 0:
        dv = T - T.mean(0)
        d = np.linalg.norm(dv, axis=1, keepdims=True) + 1e-12
        F -= grav * sp * dv / d
    for (c0, R, st) in balloons:
        dv = T - c0
        d = np.linalg.norm(dv, axis=1) + 1e-12
        m = d < R
        F[m] += (st * sp * (R - d[m]) / R / d[m])[:, None] * dv[m]
    return F, G


def motion_cap(cur, s, tot, ex, sp, win):
    """per-point cap: a quarter of the distance to strands that do not meet it at a nearby crossing."""
    kk = min(24, len(cur))
    dd, jj = cKDTree(cur).query(cur, k=kk)
    sep = cyc(s[jj], s[:, None], tot)
    ok = sep > np.maximum(1.6 * dd, 0.5 * sp)
    passes = ex['passes']
    if passes:
        ps = np.array([p[0] for p in passes]); pc = np.array([p[1] for p in passes])
        o = np.argsort(ps); ps = ps[o]; pc = pc[o]
        k = np.searchsorted(ps, s) % len(ps); km = (k - 1) % len(ps)
        d1 = cyc(s, ps[k], tot); d2 = cyc(s, ps[km], tot)
        nc = np.where(d1 < d2, pc[k], pc[km]); nd = np.minimum(d1, d2)
        near = nd < win * sp
        same = (nc[jj] == nc[:, None]) & near[jj] & near[:, None]
        ok &= ~same
    dmin = np.where(ok, dd, np.inf).min(1)
    return 0.25 * np.minimum(dmin, 4 * sp)


def relax2(P, z, steps=40, sp=0.02, alpha=0.12, rep=3.0, xrep=3.0, ang_k=0.15, check_every=4,
           tension=0.25, balloons=(), win=3.0, min_a=0.004, record=True, xlong=4.0, xlong_r=20.0, grav=0.0, xx=5.0, capmin=0.0, fscale=1.0, nsmooth=2, guard=True):
    ex0 = extract(P, z)
    c0 = code(ex0)
    states = []
    def uniform(Q, exq):
        """uniform resampling at sp/2 (for the dynamics); returns (Q2, ex2) or None."""
        h = sp / 2
        if exq['n']:
            ps = np.sort([pp[0] for pp in exq['passes']])
            gaps = np.diff(np.r_[ps, ps[0] + exq['total']])
            h = float(np.clip(0.3 * gaps.min(), sp / 10, sp / 2))
        Q2, _ = resample(Q, np.zeros(len(Q)), h)
        if exq['n'] == 0:
            return Q2, extract(Q2, np.zeros(len(Q2)))
        ex2 = extract_track_by_position(Q2, Q, exq)
        if ex2 is None or code(ex2) != c0:
            return None
        return Q2, ex2
    def display(Q, exq):
        if exq['n'] == 0:
            return Q.copy(), np.zeros(len(Q))
        rr = refine(Q, exq, sp)
        if rr is None or code(extract(rr[0], rr[1])) != c0:
            return None
        return rr[0], rr[1]
    u = uniform(P, ex0)
    if u is None:
        cur, exprev = P.copy(), ex0
    else:
        cur, exprev = u
    last_disp = display(cur, exprev) or (P.copy(), z.copy())
    if guard:
        from quality import quality as _quality
        q_prev = _quality(last_disp[0], last_disp[1], sp)['score']
    a = alpha
    k = 0
    while k < steps:
        S, L = cumlen(cur); s = S[:-1]; tot = S[-1]
        cap = np.maximum(motion_cap(cur, s, tot, exprev, sp, win), 0.25 * capmin * sp)
        start = cur.copy()
        trial = cur.copy()
        hcur = float(np.mean(L))
        sf = min(1.0, (hcur / (sp / 2)) ** 2)      # smoothing in physical units
        for _ in range(check_every):
            F, G = forces(trial, s, tot, exprev, sp, rep, xrep, ang_k, balloons, win, xx=xx, xlong=xlong, xlong_r=xlong_r, grav=grav)
            fn = np.linalg.norm(F, axis=1, keepdims=True)
            F = F / np.maximum(1.0, fn / (0.5 * sp))
            lap = np.roll(trial, 1, 0) + np.roll(trial, -1, 0) - 2 * trial
            for _s in range(nsmooth):
                l1 = np.roll(trial, 1, 0) + np.roll(trial, -1, 0) - 2 * trial
                trial = trial + 0.5 * l1 * (a / alpha) * 0.6 * sf
                l2 = np.roll(trial, 1, 0) + np.roll(trial, -1, 0) - 2 * trial
                trial = trial - 0.53 * l2 * (a / alpha) * 0.6 * sf
            trial = trial + 0.6 * a * fscale * F + tension * a * sf * lap + (a / alpha) * G
            dsp = trial - start
            nrm = np.linalg.norm(dsp, axis=1)
            sc = np.minimum(1.0, cap / np.maximum(nrm, 1e-15))
            trial = start + dsp * sc[:, None]
        if exprev['n'] == 0:
            ex = extract(trial, np.zeros(len(trial)))
            ex = ex if ex['n'] == 0 else None
        else:
            ex = extract_track(trial, exprev)
            if ex is not None and code(ex) != c0:
                ex = None
        u = uniform(trial, ex) if ex is not None else None
        disp = display(u[0], u[1]) if u is not None else None
        if disp is not None and guard:
            qs = _quality(disp[0], disp[1], sp)['score']
            if qs < min(q_prev, 0.9) - 0.03:
                disp = None
            else:
                q_prev = max(q_prev, qs)
        if disp is not None:
            cur, exprev = u
            last_disp = disp
            if record:
                states.append((disp[0].copy(), disp[1].copy()))
            k += check_every
            a = min(alpha, a * 1.25)
        else:
            a *= 0.5
            if a < min_a:
                break
    cur, curz = last_disp
    return states, (cur, curz)
