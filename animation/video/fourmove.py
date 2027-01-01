"""Geometric 4-move: two fingers grow from the two edges into their common face,
then the two finger tips are cut and reglued with two full twists (4 half twists).
"""
import math
import numpy as np
from scipy import ndimage
from geom import extract, zprofile, cumlen, resample
from move import Raster, least_path, sub_polyline, resample_open, chaikin
from record import isomorphism


def edge_interval(ex, gdart):
    c, slot = gdart
    typ = 'under' if slot % 2 == 0 else 'over'
    passes = ex['passes']; m = len(passes)
    k = [i for i, p in enumerate(passes) if p[1] == c and p[2] == typ][0]
    if slot == ex['slot_out'][(c, typ)]:
        return passes[k][0], passes[(k + 1) % m][0]
    return passes[(k - 1) % m][0], passes[k][0]


def point_at(P, S, total, s):
    N = len(P); Pc = np.vstack([P, P[:1]]); s %= total
    i = min(np.searchsorted(S, s, side='right') - 1, N - 1)
    t = (s - S[i]) / max(S[i + 1] - S[i], 1e-15)
    return Pc[i] * (1 - t) + Pc[i + 1] * t, Pc[i + 1] - Pc[i]


def unit(v):
    return v / max(np.linalg.norm(v), 1e-15)


SMOOTH_K = 0.4


def perp(v):
    return np.array([-v[1], v[0]])


def plan_fourmove(P, z, ex, Bsnap, move, spacing, fracs=(0.5, 0.35, 0.65)):
    """yield candidate plans (best first)."""
    nB, adjB, labB = Bsnap
    g = isomorphism((nB, adjB), (ex['n'], ex['adj']))
    assert g is not None
    d1, d2, sgn = move
    total = ex['total']
    S, L = cumlen(P)
    ivs = [edge_interval(ex, g(tuple(d))) for d in (d1, d2)]
    elen = [((b - a) % total) for (a, b) in ivs]
    Pc = np.vstack([P, P[:1]])
    cands = []
    for div in (2.0, 3.0):
        R = Raster(P, spacing, div=div)
        O = R.obstacles([Pc])
        free = ~O
        dist = ndimage.distance_transform_edt(free)
        for f1 in fracs:
            for f2 in fracs:
                mids = []
                for (a, b), f in zip(ivs, (f1, f2)):
                    sm = (a + ((b - a) % total) * f) % total
                    pt, tg = point_at(P, S, total, sm)
                    mids.append((sm, pt, unit(tg)))
                for s1 in (1, -1):
                    for s2 in (1, -1):
                        for off in (3, 5):
                            st = R.cell(mids[0][1] + s1 * perp(mids[0][2]) * off * R.h)
                            en = R.cell(mids[1][1] + s2 * perp(mids[1][2]) * off * R.h)
                            if O[st] or O[en]:
                                continue
                            p = least_path(free, st, en, dist)
                            if p is None:
                                continue
                            pts = np.array([R.point(c) for c in p])
                            ln = np.sum(np.linalg.norm(np.diff(pts, axis=0), axis=1))
                            cands.append((ln, div, f1, f2, s1, s2, off, mids, pts))
                            break
        if cands:
            break
    assert cands, 'no common face found'
    cands.sort(key=lambda c: (abs(c[2] - 0.5) + abs(c[3] - 0.5), c[0]))
    seen = set()
    for ln, div, f1, f2, s1, s2, off, mids, pts in cands:
        key = (f1, f2)
        if key in seen:
            continue
        seen.add(key)
        keep = [0]
        for i in range(1, len(pts) - 1):
            if np.linalg.norm(pts[i] - pts[keep[-1]]) >= 2 * spacing / 3:
                keep.append(i)
        keep.append(len(pts) - 1)
        rho = chaikin(np.vstack([mids[0][1], pts[keep], mids[1][1]]), 3)
        rho = resample_open(rho, max(20, int(ln / (spacing / 2))))
        # clearance along rho, ignoring the two windows that the fingers replace
        win = [min(1.5 * spacing, 0.3 * e) for e in elen]
        Rr = Raster(P, spacing, div=3.0)
        keep_pts = []
        for i in range(len(P)):
            sI = S[i]
            if any(abs(((sI - m[0] + total / 2) % total) - total / 2) < 3 * wv for m, wv in zip(mids, win)):
                continue
            keep_pts.append(i)
        # polylines of the curve without the windows
        lines, curl = [], []
        for i in keep_pts:
            if curl and i != curl[-1] + 1:
                lines.append(P[curl]); curl = []
            curl.append(i)
        if curl:
            lines.append(P[curl])
        O2 = Rr.obstacles([l for l in lines if len(l) > 1])
        d2 = ndimage.distance_transform_edt(~O2) * Rr.h
        clear = np.array([d2[Rr.cell(q)] for q in rho])
        i0, i1 = int(0.25 * len(clear)), max(int(0.75 * len(clear)), int(0.25 * len(clear)) + 1)
        mid = clear[i0:i1]
        w = float(np.clip(0.8 * mid.min(), 0.6 * spacing, min(4.0 * spacing, 0.35 * min(elen))))
        dr = np.linalg.norm(np.diff(rho, axis=0), axis=1); csr = np.concatenate([[0], np.cumsum(dr)])
        Lr = csr[-1]
        cands_im = {i0 + int(np.argmax(mid))}
        for f in (0.5, 0.4, 0.6, 0.33, 0.67):
            cands_im.add(int(np.argmin(np.abs(csr - f * Lr))))
        for im in sorted(cands_im):
            cl = float(clear[im])
            s_cm = float(csr[im])
            room = min(s_cm, Lr - s_cm)          # length available for each finger + half the twist
            for dfac in (0.24, 0.16, 0.10):
                delta = float(np.clip(dfac * cl, 0.4 * spacing, 2.5 * spacing))
                delta = min(delta, max(0.25 * spacing, (room - 0.6 * w) / 2.6))
                for fac in (1.0, 0.7, 0.45):
                    Wt = float(np.clip(1.4 * cl, 2.4 * spacing, 12.0 * spacing)) * fac
                    Wt = min(Wt, 1.5 * cl)
                    for style in ('T',):
                        yield dict(iv=ivs, mids=mids, rho=rho, w=w, sgn=sgn, elen=elen, clear=clear,
                                   s_cm=s_cm, cm=rho[im], delta=delta, Wt=Wt, im=im, style=style)


def _point_at(P, S, total, s):
    N = len(P); Pc = np.vstack([P, P[:1]]); s %= total
    i = min(np.searchsorted(S, s, side='right') - 1, N - 1)
    t = (s - S[i]) / max(S[i + 1] - S[i], 1e-15)
    return Pc[i] * (1 - t) + Pc[i + 1] * t, Pc[i + 1] - Pc[i]


def finger(rho, length, w, base_pt, base_tan, clear=None, flare_hw=None, flare_len=None):
    """finger polyline along rho from its start, of given length; returns (sideA, cap, sideB)."""
    d = np.linalg.norm(np.diff(rho, axis=0), axis=1); cs = np.concatenate([[0], np.cumsum(d)])
    length = max(min(length, cs[-1]), 1e-6)
    m = max(4, int(length / (w / 3)))
    t = np.linspace(0, length, m)
    C = np.stack([np.interp(t, cs, rho[:, 0]), np.interp(t, cs, rho[:, 1])], 1)
    T = np.gradient(C, axis=0)
    T = T / np.maximum(np.linalg.norm(T, axis=1, keepdims=True), 1e-15)
    Nn = np.stack([-T[:, 1], T[:, 0]], 1)
    # taper near the base so the finger leaves the edge smoothly
    taper = np.clip(t / (1.5 * w), 0, 1); taper = 0.35 + 0.65 * taper
    hw = (w / 2) * taper
    if clear is not None:
        cl = np.interp(t, cs, clear)
        hw = np.minimum(hw, 0.45 * cl)
    if flare_hw is not None and flare_hw > w / 2 and flare_len:
        u = np.clip((t - (length - flare_len)) / flare_len, 0, 1)
        u = u * u * (3 - 2 * u)
        target = flare_hw if clear is None else np.minimum(flare_hw, 0.7 * cl)
        hw = hw + (np.maximum(target, hw) - hw) * u
    hw = np.maximum(hw, 0.05 * w)
    A = C + Nn * hw[:, None]
    B = C - Nn * hw[:, None]
    return A, B, C[-1], T[-1], Nn[-1]


def build_curve(P, z, ex, plan, lam1, lam2, theta, spacing, smooth=True):
    """curve with both fingers grown (fractions lam1, lam2) and tips twisted by theta.
    returns P_new, z_new, mask_highlight, mask_cut."""
    total = ex['total']
    S, L = cumlen(P)
    rho = plan['rho']; w = plan['w']
    d = np.linalg.norm(np.diff(rho, axis=0), axis=1); Lr = d.sum()
    csr = np.concatenate([[0], np.cumsum(d)])
    delta = plan['delta']; Wt = plan['Wt']; s_cm = plan['s_cm']; cm = plan['cm']
    im = plan['im']
    hdir = unit(rho[min(len(rho) - 1, im + 3)] - rho[max(0, im - 3)])
    vdir = perp(hdir)
    clr = plan.get('clear')
    ee = 1.5 * delta
    bell = plan.get('style', 'bell') == 'bell'
    H = Wt / 2
    room = min(s_cm, Lr - s_cm)
    rr = float(min(0.45 * H, 0.6 * (room - delta - 0.6 * w)))
    if rr < 0.4 * delta:
        bell = False
    if bell:
        lens = [s_cm - delta - rr, (Lr - s_cm) - delta - rr]
    else:
        lens = [s_cm - delta - ee, (Lr - s_cm) - delta - ee]
    specs = [(0, rho, lam1, clr), (1, rho[::-1], lam2, None if clr is None else clr[::-1])]
    fingers = []
    for (k, r, lam, cl), ln in zip(specs, lens):
        sm, pt, tg = plan['mids'][k]
        if bell:
            A, B, tip, T, Nn = finger(r, lam * max(ln, 1e-6), w, pt, tg, cl, flare_hw=H - rr, flare_len=1.6 * rr)
        else:
            A, B, tip, T, Nn = finger(r, lam * max(ln, 1e-6), w, pt, tg, cl)
        fingers.append((sm, tg, A, B, tip, T, Nn))
    def bez(p0, t0, p1, t1, n):
        """cubic Bezier from p0 (leaving along t0) to p1 (arriving along t1); interior points."""
        c1 = p0 + t0; c2 = p1 - t1
        u = np.linspace(0, 1, n)[1:-1][:, None]
        return list((1 - u) ** 3 * p0 + 3 * (1 - u) ** 2 * u * c1 + 3 * (1 - u) * u ** 2 * c2 + u ** 3 * p1)
    # tips of the bell fingers: the end cap is a straight 'column' from tT to tB
    tips = []
    for (sm, tg, A, B, tip, T, Nn) in fingers:
        tips.append((tip, T))
    def tip_frame(fi, first):
        tip, T = tips[fi]
        nf = unit(first[-1] - tip)
        hw_t = np.linalg.norm(first[-1] - tip)
        Hc = max(H, hw_t + 0.2 * rr)
        return tip + rr * T + Hc * nf, tip + rr * T - Hc * nf, T, nf
    win0 = min(1.5 * spacing, 0.3 * min(plan['elen']))
    firsts, frames = [], []
    for fi in range(2):
        sm_, tg_, A_, B_ = fingers[fi][:4]
        p_in_, _ = _point_at(P, S, total, sm_ - win0)
        fst = A_ if np.linalg.norm(A_[0] - p_in_) <= np.linalg.norm(B_[0] - p_in_) else B_
        firsts.append(fst); frames.append(tip_frame(fi, fst))
    vc = unit(frames[0][0] - frames[0][1])
    cc = sum(f[0] + f[1] for f in frames) / 4.0
    span = 0.5 * sum(np.linalg.norm(f[0] - f[1]) for f in frames)
    zc = np.concatenate([z, z[:1]])
    def zat(s):
        s %= total
        i = min(np.searchsorted(S, s, side='right') - 1, len(P) - 1)
        t = (s - S[i]) / max(S[i + 1] - S[i], 1e-15)
        return zc[i] * (1 - t) + zc[i + 1] * t
    win = min(1.5 * spacing, 0.3 * min(plan['elen']))
    full = (lam1 >= 1 - 1e-9) and (lam2 >= 1 - 1e-9)
    order = sorted(range(2), key=lambda i: fingers[i][0])
    out, hl, cut, zs, tags = [], [], [], [], []
    def add(pts, zz, h=False, c=False, tag='e'):
        tl = tag if isinstance(tag, list) else [tag] * len(pts)
        for q, qz, tg_ in zip(pts, zz, tl):
            out.append(np.asarray(q, float)); zs.append(float(qz)); hl.append(h); cut.append(c); tags.append(tg_)
    def segment(a, b, n):
        return [a + (b - a) * t for t in np.linspace(0, 1, n)[1:-1]]
    nh = max(30, int(Wt / (spacing / 4)))
    for idx_e, fi in enumerate(order):
        sm, tg, A, B, tip, T, Nn = fingers[fi]
        prev = fingers[order[idx_e - 1]][0] + win
        s_start = sm - win
        seg, idx = sub_polyline(P, S, total, prev, s_start)
        zseg = [zat(prev)] + list(z[idx]) + [zat(s_start)]
        sseg = [prev] + [S[i] for i in idx] + [s_start]
        def on_edge(sv_):
            for (a_, b_) in plan['iv']:
                if 0 <= (sv_ - a_) % total <= (b_ - a_) % total:
                    return True
            return False
        for q_, zq_, sq_ in zip(seg[:-1], zseg[:-1], sseg[:-1]):
            add([q_], [zq_], h=bool(plan.get('hl_edges')) and on_edge(sq_))
        p_in = seg[-1]
        if np.linalg.norm(A[0] - p_in) <= np.linalg.norm(B[0] - p_in):
            first, second = A, B
        else:
            first, second = B, A
        add([p_in], [zat(s_start)])
        add(first, [0.0] * len(first), h=True, tag='f')
        if bell:
            tT, tB, Tt, nf = frames[fi]
            k1 = 0.55 * max(np.linalg.norm(tT - first[-1]), 1e-9)
            con1 = bez(first[-1], Tt * k1, tT, -nf * k1, 12)
            add(con1 + [tT], [0.0] * (len(con1) + 1), h=True, tag='f')
            if full:
                off = -1.0 if fi == 0 else 1.0
                oth = 1 - fi
                # direction from this cap to the other cap (both caps are columns tT -> tB)
                f_o = fingers[oth]
                A_o, B_o = f_o[2], f_o[3]
                tip_o, T_o = tips[oth]
                mid_o = tip_o + rr * T_o
                mid_s = tips[fi][0] + rr * tips[fi][1]
                hc = unit(mid_o - mid_s) * (-off)       # +hdir convention: from cap 0 to cap 1
                sep = 0.5 * np.linalg.norm(mid_o - mid_s)
                cap, capz = [], []
                for tau in np.linspace(0, 1, nh)[1:]:
                    base = tT + (tB - tT) * tau
                    tau_abs = float(np.clip((span / 2 - (base - cc) @ vc) / span, 0, 1))
                    ph = theta * tau_abs
                    cap.append(base + off * sep * (math.cos(ph) - 1.0) * hc)
                    capz.append(off * 1.2 * math.sin(ph))
                add(cap, capz, h=True, tag='k')
                jbreak = len(out) - 1
                if np.linalg.norm(cap[-1] - tB) > 0.15 * delta:
                    cut[jbreak] = True
                    add([tB], [0.0], h=True, tag='b')
                else:
                    tags[-1] = 'b'
            else:
                col = [tT + (tB - tT) * u for u in np.linspace(0, 1, 14)[1:-1]]
                add(col + [tB], [0.0] * (len(col) + 1), h=True, tag='k')
                tags[-1] = 'b'
            k2 = 0.55 * max(np.linalg.norm(second[-1] - tB), 1e-9)
            con2 = bez(tB, -nf * k2, second[-1], -Tt * k2, 12)
            add(con2, [0.0] * len(con2), h=True, tag='f')
            add(second[::-1], [0.0] * len(second), h=True, tag='f')
            continue
        if full:
            off = -1.0 if fi == 0 else 1.0
            sv = 1.0 if (first[-1] - tip) @ vdir > 0 else -1.0
            xo = cm + off * (delta + ee) * hdir          # outer column, outside the twist box
            xi = cm + off * delta * hdir                 # where the twisting strand starts
            # connector: finger side -> up/down the outer column -> across to the twist top
            top_o = xo + sv * (Wt / 2) * vdir
            top_i = xi + sv * (Wt / 2) * vdir
            con1 = segment(first[-1], top_o, 8) + [top_o] + segment(top_o, top_i, 5)
            add(con1, [0.0] * len(con1), h=True, tag='f')
            Ys = np.linspace(sv * Wt / 2, -sv * Wt / 2, nh)
            cap, capz, taus = [], [], []
            for Y in Ys:
                tau = (Wt / 2 - Y) / Wt
                ph = theta * tau
                cap.append(cm + Y * vdir + off * delta * math.cos(ph) * hdir)
                capz.append(off * 1.2 * math.sin(ph))
                taus.append(abs(tau if sv > 0 else 1 - tau))
            bot_i = xi - sv * (Wt / 2) * vdir
            bot_o = xo - sv * (Wt / 2) * vdir
            nocut = np.linalg.norm(cap[-1] - bot_i) <= 0.15 * delta
            # the ends of the twisting strand (well away from its crossings) are smoothed with the connectors
            ctags = ['f' if (u < 0.06 or (nocut and u > 0.94)) else 'k' for u in taus]
            add(cap, capz, h=True, tag=ctags)
            jbreak = len(out) - 1
            if np.linalg.norm(cap[-1] - bot_i) > 0.15 * delta:
                cut[jbreak] = True
                add([bot_i], [0.0], h=True, tag='b')
            con2 = segment(bot_i, bot_o, 5) + [bot_o] + segment(bot_o, second[-1], 8)
            add(con2, [0.0] * len(con2), h=True, tag='f')
            add(second[::-1], [0.0] * len(second), h=True, tag='f')
        else:
            add(second[::-1], [0.0] * len(second), h=True, tag='f')
    Pn = np.array(out); zn = np.array(zs)
    hl = np.array(hl); cut = np.array(cut)
    if smooth:
        sig = SMOOTH_K * min(w, Wt / 2)
        Pn, zn, hl, cut = smooth_runs(Pn, zn, hl, cut, tags, max(sig, 0.15 * spacing), spacing)
        Pn = relieve_corners(Pn, zn, hl, cut, spacing)
    return Pn, zn, hl, cut


def relieve_corners(P, z, hl, cut, spacing, thr=75.0, h=0.4, sig=0.8, rounds=3):
    """remove remaining sharp corners on the highlighted part (away from crossings and cuts) by a
    local Gaussian average; kept only if the number of self-intersections does not change."""
    from geom import intersections
    N = len(P)
    if N < 10:
        return P
    n0 = len(intersections(P)[0])
    Q = P.copy()
    from scipy.spatial import cKDTree
    if hl.any():
        dd, _ = cKDTree(P[hl]).query(P)
        near = dd < 4 * spacing
    else:
        near = hl
    seglen = np.linalg.norm(np.roll(Q, -1, axis=0) - Q, axis=1)
    for _ in range(rounds):
        S = np.concatenate([[0], np.cumsum(seglen)]); tot = S[-1]
        cand = []
        hh = h * spacing
        for i in np.nonzero(near & (np.abs(z) < 0.05))[0]:
            j0, j1 = (i - 1) % N, (i + 1) % N
            if cut[i] or cut[j0]:
                continue
            # neighbours at arclength distance about hh
            a = i; d = 0.0
            while d < hh and a != (i + 1) % N:
                a = (a - 1) % N; d += seglen[a]
            b = i; d = 0.0
            while d < hh and b != (i - 1) % N:
                d += seglen[b]; b = (b + 1) % N
            u = Q[i] - Q[a]; v = Q[b] - Q[i]
            nu, nv = np.linalg.norm(u), np.linalg.norm(v)
            if nu < 1e-12 or nv < 1e-12:
                continue
            ang = math.degrees(math.acos(np.clip(u @ v / nu / nv, -1, 1)))
            if ang > thr:
                cand.append(i)
        if not cand:
            break
        Qn = Q.copy()
        sg = sig * spacing
        for i in cand:
            idx = [(i + k) % N for k in range(-40, 41)]
            if any(cut[j] for j in idx):
                continue
            off = np.array([S[j] - S[i] if abs(S[j] - S[i]) < tot / 2 else (S[j] - S[i]) - np.sign(S[j] - S[i]) * tot for j in idx])
            m = np.abs(off) < 3 * sg
            idx = [j for j, mm in zip(idx, m) if mm]; off = off[m]
            if len(idx) < 5:
                continue
            for j, oj in zip(idx, off):
                wgt = np.exp(-0.5 * ((off - oj) / sg) ** 2); wgt /= wgt.sum()
                avg = wgt @ Q[idx]
                blend = math.exp(-0.5 * (oj / (1.2 * sg)) ** 2)
                Qn[j] = (1 - blend) * Q[j] + blend * avg
        if len(intersections(Qn)[0]) != n0:
            break
        Q = Qn
        seglen = np.linalg.norm(np.roll(Q, -1, axis=0) - Q, axis=1)
    return Q


def _dense(Q, h):
    d = np.linalg.norm(np.diff(Q, axis=0), axis=1); cs = np.concatenate([[0], np.cumsum(d)])
    m = max(3, int(math.ceil(cs[-1] / h)) + 1)
    t = np.linspace(0, cs[-1], m)
    return np.stack([np.interp(t, cs, Q[:, 0]), np.interp(t, cs, Q[:, 1])], 1), t, cs


def smooth_open(Q, sigma, h_out, sig_a=None, sig_b=None, taper=None):
    """Gaussian smoothing along an open polyline; endpoints and end tangents are kept.
    The kernel width may grow toward either end (sig_a at the start, sig_b at the end)."""
    sig_a = sigma if sig_a is None else sig_a
    sig_b = sigma if sig_b is None else sig_b
    smax = max(sigma, sig_a, sig_b)
    h = min(sigma / 4, h_out / 2)
    R, t, _ = _dense(Q, h)
    k = int(math.ceil(3 * smax / h))
    if len(R) < 3 or k < 1:
        return Q
    k = min(k, len(R) - 1)
    pre = 2 * R[0] - R[1:k + 1][::-1]
    post = 2 * R[-1] - R[-k - 1:-1][::-1]
    X = np.vstack([pre, R, post])
    L = t[-1]
    taper = taper if taper else 5 * sigma
    sig = sigma + (sig_a - sigma) * np.clip(1 - t / taper, 0, 1) + (sig_b - sigma) * np.clip(1 - (L - t) / taper, 0, 1)
    offs = np.arange(-k, k + 1) * h
    Y = np.empty_like(R)
    for i in range(len(R)):
        g = np.exp(-0.5 * (offs / sig[i]) ** 2); g /= g.sum()
        Y[i] = g @ X[i:i + 2 * k + 1]
    Y[0] = R[0]; Y[-1] = R[-1]
    out, _, _ = _dense(Y, h_out)
    return out


def smooth_runs(P, z, hl, cut, tags, sigma, spacing, ext=3):
    """smooth every maximal run of finger/connector points (tag 'f'), together with a few
    points of the adjacent edge, so that the joints have no corners. Helix points ('k') and
    the reglued end ('b') stay fixed."""
    N = len(P)
    tags = list(tags)
    # rotate so that index 0 lies in the middle of the longest run of ordinary edge points
    best, bi = -1, 0
    i = 0
    while i < N:
        if tags[i] == 'e':
            j = i
            while j + 1 < N and tags[j + 1] == 'e':
                j += 1
            ln = j - i + 1
            if i == 0:
                k = N - 1
                while k > j and tags[k] == 'e':
                    k -= 1; ln += 1
            if ln > best:
                best, bi = ln, (i + ln // 2) % N if i else (j - ln // 2) % N
            i = j + 1
        else:
            i += 1
    if best > 0 and bi:
        P = np.roll(P, -bi, axis=0); z = np.roll(z, -bi); hl = np.roll(hl, -bi); cut = np.roll(cut, -bi)
        tags = tags[bi:] + tags[:bi]
    i = 0
    pieces = []          # (start, end) inclusive index ranges of the smoothing domains
    while i < N:
        if tags[i] == 'f':
            j = i
            while j + 1 < N and tags[j + 1] == 'f':
                j += 1
            a, b = i, j
            # extend into the adjacent edge
            ea, da = 0, 0.0
            while (ea < ext or da < 8 * sigma) and ea < 120 and a - 1 >= 0 and tags[a - 1] == 'e':
                da += np.linalg.norm(P[a] - P[a - 1]); a -= 1; ea += 1
            eb, db = 0, 0.0
            while (eb < ext or db < 8 * sigma) and eb < 120 and b + 1 < N and tags[b + 1] == 'e':
                db += np.linalg.norm(P[b + 1] - P[b]); b += 1; eb += 1
            # fixed end points just outside the domain
            a0 = a - 1 if a - 1 >= 0 else a
            b0 = b + 1 if b + 1 < N else b
            pieces.append((a0, b0, ea > 0, eb > 0))
            i = j + 1
        else:
            i += 1
    global LAST_PIECES
    LAST_PIECES = (pieces, list(tags), P.copy())
    if not pieces:
        return P, z, hl, cut
    outP, outz, outh, outc = [], [], [], []
    cur = 0
    for (a0, b0, base_a, base_b) in pieces:
        if a0 < cur:
            a0 = cur
        # copy untouched points before the domain (including the fixed start point a0)
        for q in range(cur, a0):
            outP.append(P[q]); outz.append(z[q]); outh.append(hl[q]); outc.append(cut[q])
        Q = P[a0:b0 + 1]
        S = smooth_open(Q, sigma, spacing / 3, sig_a=(2.4 * sigma if base_a else None),
                        sig_b=(2.4 * sigma if base_b else None), taper=10 * sigma)
        d0 = np.linalg.norm(np.diff(Q, axis=0), axis=1); c0 = np.concatenate([[0], np.cumsum(d0)])
        d1 = np.linalg.norm(np.diff(S, axis=0), axis=1); c1 = np.concatenate([[0], np.cumsum(d1)])
        u = c1 / max(c1[-1], 1e-15) * c0[-1]
        zz = np.interp(u, c0, z[a0:b0 + 1])
        near = np.clip(np.searchsorted(c0, u), 0, len(Q) - 1)
        for k_ in range(len(S) - 1):          # the end point b0 is copied by the next block
            outP.append(S[k_]); outz.append(zz[k_]); outh.append(hl[a0 + near[k_]])
            outc.append(cut[a0] if k_ == 0 else False)
        cur = b0
    for q in range(cur, N):
        outP.append(P[q]); outz.append(z[q]); outh.append(hl[q]); outc.append(cut[q])
    return np.array(outP), np.array(outz), np.array(outh), np.array(outc)


def morph_prepare(PA, PB, spacing, zA=None, hlA=None, tol=0.05):
    """correspondence between two closed polylines that coincide except on a few runs.
    Returns a function t -> polyline (t=0 gives PA, t=1 gives PB, up to resampling of the
    differing runs), or None if the runs cannot be matched."""
    from scipy.spatial import cKDTree
    NA = len(PA)
    dB, jB = cKDTree(PB).query(PA)
    common = dB < tol * spacing
    if common.all() or not common.any():
        return None
    # rotate A so that it starts at a common point
    r0 = int(np.argmax(common))
    while common[(r0 - 1) % NA]:
        r0 = (r0 - 1) % NA
        if r0 == int(np.argmax(common)):
            break
    order = [(r0 + i) % NA for i in range(NA)]
    pieces = []          # list of ('c', idxA list) / ('d', idxA list)
    for i in order:
        kind = 'c' if common[i] else 'd'
        if pieces and pieces[-1][0] == kind:
            pieces[-1][1].append(i)
        else:
            pieces.append((kind, [i]))
    NB = len(PB)
    def arc(P, a, b, n):
        """open polyline of P from index a to b going forward (cyclic)."""
        idx = [a]
        k = a
        while k != b:
            k = (k + 1) % n
            idx.append(k)
        return P[idx]
    plan = []
    for pi, (kind, idx) in enumerate(pieces):
        if kind == 'c':
            plan.append(('c', PA[idx], None if zA is None else zA[idx], None if hlA is None else hlA[idx]))
        else:
            # anchors: last common point before and first common point after (in A), and their partners in B
            prevA = pieces[pi - 1][1][-1] if pi > 0 else pieces[-1][1][-1]
            nextA = pieces[(pi + 1) % len(pieces)][1][0]
            a_b, b_b = int(jB[prevA]), int(jB[nextA])
            segA = np.vstack([PA[prevA], PA[idx], PA[nextA]])
            segB = arc(PB, a_b, b_b, NB)
            if len(segB) < 2 or len(segB) > NB // 2:
                return None
            def rs(Q, m):
                d = np.linalg.norm(np.diff(Q, axis=0), axis=1); c = np.concatenate([[0], np.cumsum(d)])
                t = np.linspace(0, c[-1], m)
                return np.stack([np.interp(t, c, Q[:, 0]), np.interp(t, c, Q[:, 1])], 1)
            m = max(len(segA), len(segB), 12)
            plan.append(('d', rs(segA, m), rs(segB, m)))
    def at(t):
        out, zz, hh = [], [], []
        for item in plan:
            if item[0] == 'c':
                out.extend(list(item[1]))
                zz.extend(list(item[2]) if item[2] is not None else [0.0] * len(item[1]))
                hh.extend(list(item[3]) if item[3] is not None else [True] * len(item[1]))
            else:
                A_, B_ = item[1], item[2]
                M_ = (1 - t) * A_ + t * B_
                out.extend(list(M_[1:-1])); zz.extend([0.0] * (len(M_) - 2)); hh.extend([True] * (len(M_) - 2))
        return np.array(out), np.array(zz), np.array(hh, bool)
    return at
