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
import render20 as X
import tight as TG
from scipy.spatial import cKDTree

SRC, DST, K = sys.argv[1], sys.argv[2], int(sys.argv[3])
kind = lambda r: r['meta'][3][0][0] if r['meta'] and r['meta'][3] else ''
load = lambda k: pickle.load(open(f'{SRC}/part_{k:02d}.pkl', 'rb'))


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


def carry(pts, steps):
    """the points pts carried by the motions: each point moves by the mean of the displacements of the points of the curve,
    weighted by 1/(d^2 + e^2)^2 (d: distance), so that it goes with the curve near it"""
    p = np.array(pts, float)
    for S, D in steps:
        if not np.abs(D).max() > 0: continue
        h = np.median(np.linalg.norm(np.diff(S, axis=0), axis=1)); e2 = (0.25 * h) ** 2
        for c in range(0, len(p), 4000):
            q = p[c:c + 4000]; d2 = ((q[:, None, :] - S[None, :, :]) ** 2).sum(2); w = 1.0 / (d2 + e2) ** 2
            p[c:c + 4000] = q + (w @ D) / w.sum(1)[:, None]
    return p


def locate(S, P, tol):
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
                if 0 < len(run) < 6: par[run] = np.nan
                run = []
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


def carry_frames(frames, tidy, tol=0.02):
    """all coordinates of the frames carried by one tidying (tidy: the list of its frames' curves).  A point of a frame's curve that
    lies on the curve of the tidying goes with that curve (by its place along it); every other point (an arc that is not there
    in the tidying, a shaded region, a mark) goes with the points of the curve near it"""
    S0, S1 = tidy[0], tidy[-1]; steps = [(tidy[t], tidy[t + 1] - tidy[t]) for t in range(len(tidy) - 1)]
    out = []; gh = []; cache = {}
    for r in frames:
        P = r['P'].astype(float); key = P.tobytes()
        if key not in cache: cache[key] = locate(S0, P, tol)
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
        r['_ghost'] = int((~on).sum())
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

R = load(K); seg = runs(R); print('part', K, [(k_, a, b) for k_, a, b in seg])
i4 = [i for i, s in enumerate(seg) if '4-move' in s[0]][0]; pre = seg[:i4]
arcs = [s for s in pre if s[0] != 'tidying']; tids = [s for s in pre if s[0] == 'tidying']
assert len(arcs) == len(tids) and all(pre[2 * i] is arcs[i] and pre[2 * i + 1] is tids[i] for i in range(len(arcs))), 'arc moves and tidyings do not alternate'
TD = [tidy_curves(R, a, b)[0] for _, a, b in tids]; r_ = len(arcs); SG = []
for i, (_, a, b) in enumerate(tids):                                 # the change of the coordinates after each tidying
    sa, sb, d0, d1 = sim_fit(R[b - 1]['P'].astype(float), R[b]['P'].astype(float)); use = d0 > 0.003 and d1 < 0.004
    print(f'after tidying {i + 1}: the next scene is the picture times {sa:.4f} plus {np.round(sb, 4)} (distance {d0:.4f} -> {d1:.4f}){"" if use else "; not applied"}')
    SG.append((sa, sb) if use else (1.0, np.zeros(2)))
ops = lambda i: [o for u in range(i, r_) for o in (('tidy', TD[u]), ('sim', SG[u]))]
new = []
for i, (_, a, b) in enumerate(arcs):
    new += carry_all(R[a:b], ops(i), f'arc move {i + 1}')
cam = {k_: R[seg[i4][1]][k_] for k_ in ('c', 's')}
new = [dict(r, **cam) for r in new]
a4 = seg[i4][1]; print('last arc laid down against the picture of the 4-move in SRC: distance %.4f (one point of the curve to the other curve, at most)' % haus(new[-1]['P'].astype(float), R[a4]['P'].astype(float)))
gap = [haus(new[sum(b - a for _, a, b in arcs[:i + 1]) - 1]['P'].astype(float), new[sum(b - a for _, a, b in arcs[:i + 1])]['P'].astype(float)) for i in range(r_ - 1)]
print('between two arc moves (the arc is already moving in the first frame):', np.round(gap, 4))
newK = new + R[a4:]

# ---- part K-1: its last tidying goes straight to the picture from which the arc moves of part K start; its 4-move is carried
Rp = load(K - 1); sp = runs(Rp); j4 = [i for i, s in enumerate(sp) if '4-move' in s[0]][-1]
assert j4 == len(sp) - 1 and sp[j4 - 1][0] == 'tidying', 'part K-1 does not end with a tidying and a 4-move without a change of the curve'
ta, tb = sp[j4 - 1][1], sp[j4 - 1][2]; _, mo = tidy_curves(Rp, ta, tb); f4 = sp[j4][1]
s1 = sim_fit(Rp[tb - 1]['P'].astype(float), Rp[f4]['P'].astype(float)); s0 = sim_fit(Rp[-1]['P'].astype(float), R[0]['P'].astype(float))
print('part %d: tidying -> 4-move scene: distance %.4f -> %.4f; part %d -> part %d: times %.4f plus %s (distance %.4f -> %.4f)' % (K - 1, s1[2], s1[3], K - 1, K, s0[0], np.round(s0[1], 4), s0[2], s0[3]))
g1 = (s1[0], s1[1]) if s1[2] > 0.003 and s1[3] < 0.004 else (1.0, np.zeros(2)); g0 = (s0[0], s0[1]) if s0[2] > 0.003 and s0[3] < 0.004 else (1.0, np.zeros(2))
F0 = Rp[mo[0]]['P'].astype(float); Q = Rp[mo[-1]]['P'].astype(float)
tgt = carry_all([dict(Rp[mo[-1]])], [('sim', g1), ('sim', g0)] + ops(0), f'picture before the 4-move {K - 1}')[0]['P'].astype(float)
four = carry_all(Rp[f4:], [('sim', g0)] + ops(0), f'scene of the 4-move {K - 1}')
# the adjustment is shown in the coordinates of part K-1: without the shift and the scale that the two pictures differ by
xm, ym = Q.mean(0), tgt.mean(0); sa = float(((Q - xm) * (tgt - ym)).sum() / ((Q - xm) ** 2).sum()); sb = ym - sa * xm
pickle.dump(dict(tgt=tgt, four0=four[0]['P'], Q=Q, new=[new[0]['P'],new[81]['P'],new[82]['P'],new[163]['P'],new[164]['P'],new[245]['P'],new[246]['P'],new[327]['P']], x4=R[seg[i4][1]]['P'], orig=[R[0]['P'],R[81]['P']]), open('/tmp/tight/bc_state.pkl','wb'))
print('   before taking out: 4-move scene against target %.4f; index-matched fit residual %.4f' % (haus(four[0]['P'].astype(float), tgt), np.abs(sa * Q + sb - tgt).max()))
tgt = (tgt - sb) / sa; four = [fin(apply_sim(r, 1 / sa, -sb / sa)) for r in four]; four = [dict(r, c=Rp[f4]['c'], s=Rp[f4]['s']) for r in four]
print('adjustment before the 4-move %d: scale %.4f and shift %s taken out; largest way of a point %.3f (%.1f SP); curve of the 4-move scene against its target: %.4f' % (K - 1, sa, np.round(sb, 3), np.linalg.norm(tgt - F0, axis=1).max(), np.linalg.norm(tgt - F0, axis=1).max() / (0.02 * float(open(f'{SRC}/factor_{K:02d}.txt').read().replace('np.float64(', '').replace(')', ''))), haus(four[0]['P'].astype(float), tgt)))
Qs = [Q, tgt]
c0 = code(Rp[mo[-1]]); s_cam = float(Rp[mo[0]]['s'])


def straight(A, B, zf, tag):
    """frames of the straight motion from A to B, or None if the diagram changes on the way"""
    px = np.linalg.norm(B - A, axis=1).max() * s_cam; N = int(np.clip(px / 3.0, 24, 110)); out = []
    for k in range(1, N + 1):
        e = ease(k / N); P = A + e * (B - A); z = zf(e)
        if TG.dg(P, z)[1] != c0:
            print(f'   {tag}: the straight motion changes the diagram at frame {k} of {N}'); return None
        out.append((P, z))
    print(f'   {tag}: straight motion, {N} frames, largest way {px:.0f} px'); return out


zmo = lambda e: Rp[mo[int(round(e * (len(mo) - 1)))]]['z'].astype(float); zQ = lambda e: Rp[mo[-1]]['z'].astype(float)
plan = straight(F0, tgt, zmo, 'last tidying of part %d and the adjustment for part %d in one motion' % (K - 1, K)); keep = ta
if plan is None:
    keep = mo[-1] + 1; plan = straight(Q, tgt, zQ, 'adjustment after the tidying')
    if plan is None:
        plan = []
        raise SystemExit('the straight adjustment changes the diagram; pieces are needed')
tmpl = Rp[mo[len(mo) // 2]]; adj = []
for P, z in plan:
    r = dict(tmpl); r['P'] = P.astype(np.float32); r['z'] = z.astype(tmpl['z'].dtype); adj.append(r)
hold = [dict(adj[-1]) for _ in range(8)]
newP = Rp[:keep] + adj + hold + four
print('part %d: %d -> %d frames; part %d: %d -> %d frames' % (K - 1, len(Rp), len(newP), K, len(R), len(newK)))
if os.path.abspath(SRC) != os.path.abspath(DST):
    if os.path.exists(DST): shutil.rmtree(DST)
    shutil.copytree(SRC, DST)
pickle.dump(newP, open(f'{DST}/part_{K - 1:02d}.pkl', 'wb'), protocol=5); pickle.dump(newK, open(f'{DST}/part_{K:02d}.pkl', 'wb'), protocol=5)
pickle.dump(dict(Qs=Qs, F0=F0, arcs=arcs, tids=tids, keep=keep, nadj=len(adj)), open(f'{DST}/backcalc_{K:02d}.pkl', 'wb'))
