"""guided.py: the way from one picture of a diagram to another one in small straight steps, each followed by a smoothing of the curve
(so the curve is smoothed while it moves and no wrinkles build up, as they do on one long straight way)"""
import numpy as np
import tight as TG, straight as W
from geom import cumlen
from scipy.ndimage import gaussian_filter1d
SP = TG.SP
rough = lambda X_: float(np.degrees(np.abs(np.arctan2(*(lambda t: (t[:-1, 0] * t[1:, 1] - t[:-1, 1] * t[1:, 0], (t[:-1] * t[1:]).sum(1)))(np.diff(np.vstack([X_, X_[:2]]), axis=0)))).sum()))


def even_z(P, z, h):
    S, _ = cumlen(P); L = S[-1]; n = max(16, int(round(L / h))); s = np.arange(n) * L / n; Pc = np.vstack([P, P[:1]]); zc = np.r_[z, z[:1]]
    return np.stack([np.interp(s, S, Pc[:, k]) for k in (0, 1)], 1), np.interp(s, S, zc)


def smooth(st, c0, sig, cap=1.5):
    """the wiggles shorter than about 2 sig points (a quarter of a SP each) are taken out, if the diagram stays and the crossings do not come closer"""
    T, zz = even_z(st[0], st[1], 0.25 * SP)
    if TG.dg(T, zz)[1] != c0: return st, 0.0
    e0 = TG.extract(T, zz); cl0 = TG.close(T, e0) if e0['n'] > 1 else 9.0
    G1 = lambda X_: gaussian_filter1d(X_, sig, axis=0, mode='wrap'); A1 = G1(T); D = 2 * A1 - G1(A1) - T; m = np.linalg.norm(D, axis=1); D = D * np.minimum(1, cap * SP / np.maximum(m, 1e-12))[:, None]
    for al in (1.0, 0.6, 0.3):
        Q = T + al * D; e2 = TG.extract(Q, zz)
        if e2['n'] == e0['n'] and TG.code(e2) == c0 and (e2['n'] < 2 or TG.close(Q, e2) >= 0.9 * min(cl0, 1.9 * SP)):
            zq = TG.zprofile(Q, e2['passes'], e2['total'])
            if TG.dg(Q, zq)[1] == c0: return (Q, zq), al
    return (T, zz), 0.0


def angle(st):
    """the smallest angle (degrees) at which two strands cross"""
    P, z = st; ex = TG.extract(P, z); D = np.roll(P, -1, 0) - P; d = {}
    for p in ex['passes']: d.setdefault(p[1], []).append(D[p[3]] / max(1e-12, np.linalg.norm(D[p[3]])))
    return min((float(np.degrees(np.arccos(min(1.0, abs(v[0] @ v[1]))))) for v in d.values() if len(v) == 2), default=90.0)


def room(st):
    """the smallest distance between two strands of the picture (natural scale), in SP"""
    from anim_tight import quality
    return quality(st[0], st[1], TG.SP)['dss']


def apart(X, c0, rep, steps=24):
    """the picture with its strands pushed apart by a few steps of the usual tightening, and the straight way to it; None if there is none"""
    try: o, _ = TG.tighten(X[0], X[1], rep=rep, phases=((0.44, 0.06, steps),), ang=0.5)
    except AssertionError: return None
    for c_ in ([smooth(o[-1], c0, 3.0)[0]] if len(o) > 1 else []) + ([o[-1]] if len(o) > 1 else []):
        pc = W.way([X, c_], c0)
        if None not in pc and room(c_) > room(X) + 0.05: return c_, pc
    return None


def guided(s0, Y, c0, N=24, sig=6.0, say=print, tidy=None, amin=0.0, dmin=0.0, dsteps=8, escapes=0):
    """states from s0 to Y and the straight pieces between them; None if the way gets stuck.
    dmin: strands that come closer than this (SP) on the way are pushed apart before the next step.
    escapes: so many times, a picture from which no step is possible is first pushed apart"""
    X = s0; out = [s0]; n = 0; frac = 0.0; stuck = 0; pieces = []; esc = 0
    while frac < 1 - 1e-9:
        al = min(1.0, (1.0 / N) / max(1e-9, 1 - frac))              # a step of 1/N of the whole way, as a part of what is left
        while True:
            pr = W.pair(X, Y)
            if pr is None: say('   guided way: the pictures do not match'); return None
            A, B = pr; za = W.height(A, X); cand = (A + al * (B - A), za) if za is not None else None
            pc = W.way([X, cand], c0) if cand is not None and TG.dg(*cand)[1] == c0 else [None]
            if None not in pc: break
            al /= 2; stuck += 1
            if al < 1e-3 or stuck > 40 + 12 * esc:
                e_ = apart(X, c0, tidy[3] if tidy else 2.7) if esc < escapes else None
                if e_ is None: say('   guided way: stuck after %.0f %% of the way' % (100 * frac)); return None
                esc += 1; X = e_[0]; out.append(X); pieces += e_[1]; al = min(1.0, (1.0 / N) / max(1e-9, 1 - frac))
        frac = frac + al * (1 - frac)
        if frac < 1 - 1e-9:
            sm, a_ = smooth(cand, c0, sig)
            if a_ > 0:
                p2 = W.way([X, sm], c0)
                if None not in p2: cand = sm; pc = p2
            if tidy is not None:                                    # a few steps of the usual tightening (strands apart, crossings not flat), as far as the angle asks for it
                lam, fr, steps, rep, ang = tidy
                near = dmin > 0 and room(cand) < dmin               # two strands come close on the way: they are pushed apart before the next step
                if near or angle(cand) < amin or amin <= 0:
                    try: o, _ = TG.tighten(cand[0], cand[1], rep=rep, phases=((lam, fr, max(steps, dsteps) if near else steps),), ang=ang)
                    except AssertionError: o = [cand]
                    if len(o) > 1:
                        sm2, a2 = smooth(o[-1], c0, sig)              # (the tightening leaves small waves: the filter once more)
                        for c_ in ((sm2,) if a2 > 0 else ()) + (o[-1],):
                            p2 = W.way([X, c_], c0)
                            if None not in p2 and (near or amin <= 0 or angle(c_) >= min(amin, angle(cand) + 1)): cand = c_; pc = p2; break
        else: cand = Y
        out.append(cand); pieces += pc; X = cand
    return out, pieces


def common(states):
    """the states with the same number of points, the crossings between the same indices (as straight.pair does for two states)"""
    info = [W.edges(*s) for s in states]; m = len(info[0][2]); R = [0]
    for k in range(1, len(states)):
        (fa, Ea, pa, _), (fb, Eb, pb, _) = info[k - 1], info[k]; best = None
        for r in range(m):
            if pa == pb[r:] + pb[:r]:
                X = fa(np.array([e[0] for e in Ea])); Y = fb(np.array([Eb[(i + r) % m][0] for i in range(m)])); d = ((X - Y) ** 2).sum()
                if best is None or d < best[0]: best = (d, r)
        if best is None: return None
        R.append(R[-1] + best[1])
    n = [max(6, max(int(np.ceil(info[k][1][(i + R[k]) % m][1] / (0.3 * SP))) for k in range(len(states)))) for i in range(m)]; C = []
    for k in range(len(states)):
        f, E = info[k][0], info[k][1]; C.append(np.vstack([f(E[(i + R[k]) % m][0] + (np.arange(n[i]) + 0.5) / n[i] * E[(i + R[k]) % m][1]) for i in range(m)]))
    return np.array(C)


def even_path(states, c0, sig_t=2.5, sub=4, say=print):
    """the way through the states without the shaking from step to step: every point's way is smoothed over the steps (the two ends stay),
    and a smooth curve in time is laid through it (sub pieces per step).  Returns the straight pieces, or None"""
    from scipy.ndimage import gaussian_filter1d
    from scipy.interpolate import CubicSpline
    C = common(states)
    if C is None: return None
    N = len(C) - 1; pad = int(4 * sig_t) + 1; pad = min(pad, N)
    ext = np.concatenate([2 * C[0][None] - C[pad:0:-1], C, 2 * C[N][None] - C[N - 1:N - 1 - pad:-1]]); S = gaussian_filter1d(ext, sig_t, axis=0, mode='nearest')[pad:pad + N + 1]; S[0], S[N] = C[0], C[N]
    zs = []; back = 0
    for k in range(N + 1):
        for w in (1.0, 0.5, 0.25, 0.0):
            X = C[k] + w * (S[k] - C[k]); z = W.height(X, states[k])
            if z is not None and TG.dg(X, z)[1] == c0: break
        else: say('   even way: a state does not give heights'); return None
        back += w < 1; S[k] = X; zs.append(z)
    cs = CubicSpline(np.arange(N + 1), S, axis=0, bc_type='clamped'); u = np.arange(N * sub + 1) / sub; D = cs(u); D[::sub] = S; zz = []; lin = 0
    for j, uj in enumerate(u):
        k = min(N, int(round(uj)))
        if TG.dg(D[j], zs[k])[1] != c0:                             # where the smooth curve in time leaves the diagram: straight between the two states
            k0 = min(N - 1, int(np.floor(uj))); t = uj - k0; D[j] = (1 - t) * S[k0] + t * S[k0 + 1]; lin += 1
            if TG.dg(D[j], zs[k])[1] != c0: say('   even way: the way between two smoothed states leaves the diagram'); return None
        zz.append(zs[k])
    pcs = []
    for j in range(len(u) - 1):
        if TG.dg((D[j] + D[j + 1]) / 2, zz[j])[1] != c0 or TG.dg(D[j + 1], zz[j])[1] != c0: say('   even way: a piece leaves the diagram'); return None
        pcs.append((D[j], D[j + 1], zz[j]))
    acc = lambda X: float(np.sqrt((np.diff(X, 2, axis=0) ** 2).sum(-1)).mean() / SP)
    say('   even way: %d states, %d points; mean change of a point\'s step from one step to the next %.3f -> %.3f SP; %d states held back, %d sub-steps straight' % (N + 1, C.shape[1], acc(C), acc(S), back, lin))
    return pcs
