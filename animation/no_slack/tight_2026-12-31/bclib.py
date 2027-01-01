"""backcalc.py SRC DST K: the arc moves before the 4-move K without any tidying between them.

In SRC (raw parts of a run with tidyings) part K is: arc move 1, tidying 1, arc move 2, tidying 2, ..., arc move r, tidying r, 4-move K.
Every tidying is a motion of the curve.  It is extended to a motion of the whole plane (each point goes with the points of the curve
near it), and everything that SRC shows before a tidying is carried along by all the tidyings that come after it:

    arc move i of DST  =  arc move i of SRC, carried by the tidyings i, i+1, ..., r.

Then the pictures before and after an arc move of DST differ only in the arc, and the last one is the picture of SRC before the
4-move K.  The picture before the first arc move is the old one carried by all r tidyings; the way to it is one adjustment of the
whole curve, which is put before the 4-move K-1 (into the last tidying of part K-1; the scene of the 4-move K-1 is carried too).

    python3 backcalc.py wm_raw wb 10"""
import sys, os, pickle, shutil, numpy as np
sys.path.insert(0, '/home/claude/w16'); sys.path.insert(0, '/tmp/tight')

import tight as TG
from scipy.spatial import cKDTree

kind = lambda r: r['meta'][3][0][0] if r['meta'] and r['meta'][3] else ''


def runs(R):
    out = []; i = 0
    while i < len(R):
        j = i
        while j < len(R) and kind(R[j]) == kind(R[i]):
            j += 1
        out.append((kind(R[i]), i, j)); i = j
    return out


def steps_of(R, a, b):
    """the motion of the curve in the tidying R[a:b]: pairs (points, displacement to the next frame)"""
    n = max(len(R[t]['P']) for t in range(a, b)); mo = [t for t in range(a, b) if len(R[t]['P']) == n]
    assert mo == list(range(mo[0], mo[-1] + 1)), 'frames of the motion are not consecutive'
    return [(R[t]['P'].astype(float), R[t + 1]['P'].astype(float) - R[t]['P'].astype(float)) for t in mo[:-1]], mo


EPS = [None]                                                        # width of the weights in carry (None: a quarter of the point spacing)


def carry(pts, steps):
    """the points pts carried by the motions: each point moves by the mean of the displacements of the points of the curve,
    weighted by 1/(d^2 + e^2)^2 (d: distance), so that it goes with the curve near it"""
    p = np.array(pts, float)
    for S, D in steps:
        if not np.abs(D).max() > 0: continue
        h = np.median(np.linalg.norm(np.diff(S, axis=0), axis=1)); e2 = (0.25 * h) ** 2 if EPS[0] is None else EPS[0] ** 2
        for c in range(0, len(p), 4000):
            q = p[c:c + 4000]; d2 = ((q[:, None, :] - S[None, :, :]) ** 2).sum(2); w = 1.0 / (d2 + e2) ** 2
            p[c:c + 4000] = q + (w @ D) / w.sum(1)[:, None]
    return p


def locate(S, P, tol, plain=False, short=6):
    """for the points P of a closed curve: where they lie on the closed polygon S (index of the edge + fraction), nan where the curve P
    does not run along S.  The place is followed from point to point, so that near a crossing a point stays on its own strand."""
    n = len(S); seg = S[(np.arange(n) + 1) % n] - S; sl = np.maximum(np.linalg.norm(seg, axis=1), 1e-12); M = 6; fr = (np.arange(M) + 0.5) / M
    dense = (S[:, None, :] + fr[None, :, None] * seg[:, None, :]).reshape(-1, 2); dj = np.repeat(np.arange(n), M)
    d, ix = cKDTree(dense).query(P, k=10, distance_upper_bound=3 * tol + sl.max()); N = len(P); cand = []
    for k in range(N):
        c = {}
        for j in {int(dj[i]) for i, dd in zip(ix[k], d[k]) if np.isfinite(dd)}:
            f = float(np.clip(((P[k] - S[j]) @ seg[j]) / (sl[j] ** 2), 0, 1)); dist = float(np.linalg.norm(S[j] + f * seg[j] - P[k]))
            if dist < tol: c[round(j + f, 6)] = dist
        cand.append(sorted(c.items()))
    cyc = lambda x: (x + n / 2) % n - n / 2
    ds = np.linalg.norm(np.roll(P, -1, 0) - P, axis=1)                                    # to the next point
    def ahead(k, c, sgn):                                                                 # how many of the next points go on from the place c
        p = c; sc = 0
        for m in range(1, 9):
            p = p + sgn * ds[(k + m - 1) % N] / sl[int(p) % n]
            if any(abs(cyc(q - p)) < 1.0 for q, _ in cand[(k + m) % N]): sc += 1
        return sc
    par = np.full(N, np.nan); best = None
    for k in range(N):                                                                    # a sure start: one place only, and the curve goes on from it
        if cand[k] and max(abs(cyc(q - cand[k][0][0])) for q, _ in cand[k]) < 1.0:
            sc = [(ahead(k, cand[k][0][0], sg), sg) for sg in (1, -1)]
            if max(sc)[0] >= 7: best = (k, max(sc)[1]); break
    assert best is not None, 'the curve does not run along the polygon anywhere'
    k0, sgn = best; par[k0] = cand[k0][0][0]; prev = par[k0]
    for m in range(1, N):
        k = (k0 + m) % N; c = cand[k]
        if not c: prev = None; continue
        if prev is not None:
            pred = prev + sgn * ds[(k - 1) % N] / sl[int(prev) % n]; q = min(c, key=lambda t: abs(cyc(t[0] - pred)))
            if abs(cyc(q[0] - pred)) < max(1.0, 0.75 * ds[(k - 1) % N] / sl[int(prev) % n]): par[k] = q[0] % n; prev = par[k]; continue
            prev = None
        sc = [(ahead(k, q, sgn), -dist, q) for q, dist in c]; b = max(sc)
        if b[0] >= 5: par[k] = b[2] % n; prev = par[k]
    on = ~np.isnan(par)                                                                   # short pieces count as off the polygon
    idx = np.nonzero(on)[0]
    if len(idx) and len(idx) < N:
        st = int(np.nonzero(~on)[0][0]); order = (st + np.arange(N)) % N; run = []
        for k in list(order) + [st]:
            if on[k] and k != st: run.append(k)
            else:
                if 0 < len(run) < short: par[run] = np.nan
                run = []
    if plain: return par, np.zeros(N)
    off = np.full(N, np.nan); ok = ~np.isnan(par)
    if ok.any(): off[ok] = np.linalg.norm(along(S, par[ok]) - P[ok], axis=1)
    # a piece counts as lying on the polygon only if most of its points are really on it (an arc that crosses a strand at a small angle
    # is near it for a while, but not on it); at the two ends of a piece the points keep their distance from the polygon (keep = 1),
    # inside it they are put on it (keep = 0: the polygon cuts a small hook of the curve short, as the tidying itself does)
    keep = np.ones(N)
    if ok.all(): keep[:] = 0
    elif ok.any():
        st = int(np.nonzero(~ok)[0][0]); order = (st + np.arange(N)) % N; run = []
        for k in list(order) + [st]:
            if ok[k] and k != st: run.append(k)
            else:
                if run:
                    if np.mean(off[run] < 0.2 * tol) < 0.7: par[run] = np.nan
                    else:
                        m = len(run); e = np.minimum(np.arange(m), m - 1 - np.arange(m)); x = np.clip(1 - e / 6.0, 0, 1); keep[run] = x * x * (3 - 2 * x)
                run = []
    return par, keep


def along(S, par):
    j = np.floor(par).astype(int) % len(S); f = (par - np.floor(par))[:, None]; return S[j] * (1 - f) + S[(j + 1) % len(S)] * f


def carry_frames(frames, tidy, tol=0.02, plain=False, short=6):
    """all coordinates of the frames carried by one tidying (tidy: the list of its frames' curves).  A point of a frame's curve that
    lies on the curve of the tidying goes with that curve (by its place along it); every other point (an arc that is not there
    in the tidying, a shaded region, a mark) goes with the points of the curve near it"""
    S0, S1 = tidy[0], tidy[-1]; steps = [(tidy[t], tidy[t + 1] - tidy[t]) for t in range(len(tidy) - 1)]
    out = []; gh = []; cache = {}
    for r in frames:
        P = r['P'].astype(float); key = P.tobytes()
        if key not in cache: cache[key] = locate(S0, P, tol, plain, short)
        par, keep = cache[key]; on = ~np.isnan(par); r = dict(r); r['_par'] = (par, keep); gh.append(P[~on])
        if r.get('tint') is not None and len(r['tint']): gh.append(np.asarray(r['tint'], float))
        if r.get('face') is not None: gh.append(np.asarray(r['face'][0], float))
        for m in (r.get('marks') or []): gh.append(np.asarray(m[0], float)[None])
        for kx in ('cut', 'rings', 'outline', 'ghost', 'bend'):
            assert not r.get(kx), f'frame with {kx}: not carried'
        out.append(r)
    allp = np.vstack(gh); u, inv = np.unique(allp, axis=0, return_inverse=True); v = carry(u, steps)[np.asarray(inv).ravel()]; pos = 0
    def take(n):
        nonlocal pos
        a = v[pos:pos + n]; pos += n; return a
    for r in out:
        par, keep = r.pop('_par'); on = ~np.isnan(par); P = r['P'].astype(float); Pn = P.copy(); Pn[on] = along(S1, par[on]) + keep[on, None] * (P[on] - along(S0, par[on])); Pn[~on] = take(int((~on).sum())); r['P'] = Pn.astype(np.float64)
        if r.get('tint') is not None and len(r['tint']): r['tint'] = take(len(r['tint']))
        if r.get('face') is not None: r['face'] = (take(len(r['face'][0])),) + tuple(r['face'][1:])
        if r.get('marks'): r['marks'] = [(take(1)[0],) + tuple(m[1:]) for m in r['marks']]
        r['_ghost'] = int((~on).sum()); r['_off'] = ~on
    assert pos == len(v)
    return out


def dense(S, M=8):
    n = len(S); seg = S[(np.arange(n) + 1) % n] - S; fr = (np.arange(M) + 0.5) / M; return (S[:, None, :] + fr[None, :, None] * seg[:, None, :]).reshape(-1, 2)


def sim_fit(A, B):
    """a, b with a A + b near the closed curve B (a scale and a shift; the program that made the frames moves the picture to the
    middle at the start of a scene).  Returns a, b, the largest distance before and after (of the nearest 85 % of the points)"""
    D = dense(B); tr = cKDTree(D); lo, hi = A.min(0), A.max(0); lo2, hi2 = B.min(0), B.max(0)
    a = float(np.linalg.norm(hi2 - lo2) / np.linalg.norm(hi - lo)); b = (lo2 + hi2) / 2 - a * (lo + hi) / 2; d0 = np.sort(tr.query(A)[0])[int(0.85 * len(A))]
    for it in range(30):
        Y = a * A + b; d, i = tr.query(Y); m = d <= np.sort(d)[int(0.85 * len(A))]; x, y = A[m], D[i[m]]; xm, ym = x.mean(0), y.mean(0)
        a = float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum()); b = ym - a * xm
    d1 = np.sort(tr.query(a * A + b)[0])[int(0.85 * len(A))]
    return a, b, float(d0), float(d1)


def apply_sim(r, a, b):
    r = dict(r); r['P'] = a * np.asarray(r['P'], float) + b
    if r.get('tint') is not None and len(r['tint']): r['tint'] = a * np.asarray(r['tint'], float) + b
    if r.get('face') is not None: r['face'] = (a * np.asarray(r['face'][0], float) + b,) + tuple(r['face'][1:])
    if r.get('marks'): r['marks'] = [(a * np.asarray(m[0], float) + b, m[1] * a) + tuple(m[2:]) for m in r['marks']]
    return r


def carry_all(frames, ops, tag):
    """the frames carried by tidyings ('tidy', curves) and changes of the coordinates ('sim', (a, b)) one after the other;
    the diagram of every frame must stay"""
    cs = [code(r) for r in frames]; fr = frames; u = 0; nt = sum(1 for o in ops if o[0] == 'tidy')
    for op, arg in ops:
        if op == 'sim':
            fr = [apply_sim(r, *arg) for r in fr]; continue
        u += 1; fr = carry_frames(fr, arg); bad = [i for i, r in enumerate(fr) if TG.dg(r['P'], r['z'].astype(float))[1] != cs[i]]
        print(f'   {tag}: tidying {u} of {nt}: points off the curve {fr[0]["_ghost"]} (first frame), {fr[-1]["_ghost"]} (last frame) of {len(fr[0]["P"])}; frames with another diagram: {len(bad)} {bad[:6]}', flush=True)
    return [fin(r) for r in fr]


def fin(r):
    r = dict(r); r.pop('_ghost', None); r['P'] = np.asarray(r['P'], np.float32)
    if r.get('tint') is not None and len(r['tint']): r['tint'] = np.asarray(r['tint'], np.float32)
    return r


def tidy_curves(R, a, b):
    n = max(len(R[t]['P']) for t in range(a, b)); mo = [t for t in range(a, b) if len(R[t]['P']) == n]
    assert mo == list(range(mo[0], mo[-1] + 1)), 'frames of the motion are not consecutive'
    return [R[t]['P'].astype(float) for t in mo], mo


code = lambda r: TG.dg(r['P'].astype(float), r['z'].astype(float))[1]
haus = lambda A, B: max(cKDTree(B).query(A)[0].max(), cKDTree(A).query(B)[0].max())
ease = lambda x: 0.5 - 0.5 * np.cos(np.pi * x)

