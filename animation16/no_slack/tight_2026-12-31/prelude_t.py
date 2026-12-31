"""The scenes before the 4-moves on three half twists (moves 5, 10, 11, 14, 15, 16), made anew.      python3 prelude.py DIR_IN DIR_OUT [MOVE ...]

Before: the two strands were coloured only after they had been brought together, one lay almost on the other, and then all crossings ran
into the dotted circle within half a second.  Now: (1) both strands are red and blue from the beginning; (2) the space between them is made
smaller, and they keep a visible distance; (3) the crossings slide along the two strands into the circle, at a limited speed and with a
caption of their own; (4) the view is at rest before the strands are cut.  The states with the band straight (start of the turn) and
everything after them are those of DIR_IN; every new frame is checked to show the same diagram."""
import sys, os, pickle, math, shutil
import numpy as np
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter1d
import ribbon as R, render2 as V, fastgeom
from geom import extract, cumlen, zprofile
from move import sub_polyline, resample_open
RAW = os.environ.get('RAW', 'w16a'); A, SP = R.A, R.SP; ease = lambda x: (lambda t: t * t * (3 - 2 * t))(min(max(x, 0.0), 1.0))
ROUND = 14
GAPW = 1.8 * SP                                                 # distance of the two strands when they are side by side
S1 = ('The red and the blue strand cross three times. First, they are brought side by side (an isotopy of the plane).', '赤と青の 2 本は 3 回交わっている．まず，間を縮めて 2 本を並べる（平面上の変形）')
S1b = ('Then some room is made around them (an isotopy of the plane).', '次に，2 本のまわりに場所を空ける（平面上の変形）')
S2 = ('The three crossings slide along the two strands into the dotted circle (an isotopy of the plane).', '並んだ 2 本に沿って，3 個の交点を点線の円の中へ集める（平面上の変形）')
bits = lambda b, n: np.zeros(n, bool) if b is None else (b.astype(bool) if b.dtype == bool else np.unpackbits(b, count=n).astype(bool))
length = lambda Q: np.linalg.norm(np.diff(Q, axis=0), axis=1).sum()


def span(ps, S, total, r):
    """the strand r from a little before its first crossing to a little after its last one, as parameters of the curve"""
    m = len(ps); fwd = (r[1] - r[0]) % m == 1; sg = 1 if fwd else -1; f, l = r[0], r[-1]; pr, nx = (f - sg) % m, (l + sg) % m
    ga, gb = ((ps[f][0] - ps[pr][0]) * sg) % total, ((ps[nx][0] - ps[l][0]) * sg) % total
    x, y = (ps[f][0] - sg * min(0.45 * ga, 4 * SP)) % total, (ps[l][0] + sg * min(0.45 * gb, 4 * SP)) % total
    return (x, y) if fwd else (y, x)


def look(P, z, B, tw):
    """strands, their masks, and for every face between two crossings the vertices of the two edges"""
    ex, ra, rb, par = R.strands(P, z, B, tw); ps = ex['passes']; m = len(ps); S = cumlen(P)[0]; total = S[-1]; out = []
    for r in (ra, rb):
        x, y = span(ps, S, total, r); w = (S[:-1] - x) % total <= (y - x) % total; ed = []
        for i in range(len(tw) - 1):
            f = (r[i + 1] - r[i]) % m == 1; a, b = (r[i], r[i + 1]) if f else (r[i + 1], r[i])
            Q, idx = sub_polyline(P, S, total, ps[a][0], ps[b][0]); ed.append((Q, np.array(idx, int)))
        E = np.stack([np.interp([x, y], S, np.r_[P[:, j], P[0, j]]) for j in (0, 1)], 1); out.append(dict(mask=w, ends=E, edges=ed, up=(r[1] - r[0]) % m == 1))
    return out


def name(L, ends):
    """(red, blue): red is the strand whose ends are closest to `ends`"""
    d = lambda q: min(np.linalg.norm(q - ends, axis=1).sum(), np.linalg.norm(q[::-1] - ends, axis=1).sum())
    L = L if d(L[0]['ends']) <= d(L[1]['ends']) else L[::-1]
    return L if L[0]['up'] else [dict(q, edges=q['edges'][::-1]) for q in L]      # the faces in the order along the red strand


def push(Q, F, c):
    """the arc Q, moved away from the arc F (with the same ends) where it is closer than c; at the two ends the distance goes to 0"""
    s = np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]; t = np.minimum(s, s[-1] - s); D = resample_open(F, max(60, int(length(F) / (0.1 * SP))))
    X = Q.copy(); want = c * (1 - np.exp(-(t / (1.6 * SP)) ** 1.5))
    for _ in range(3):
        d, j = cKDTree(D).query(X); T = np.gradient(D, axis=0)[j]; N = np.stack([-T[:, 1], T[:, 0]], 1) / np.maximum(np.linalg.norm(T, axis=1), 1e-12)[:, None]
        side = np.sign((N * (Q - D[cKDTree(D).query(Q)[1]])).sum(1)); side = 1.0 if side[len(Q) // 6: -max(1, len(Q) // 6)].sum() >= 0 else -1.0
        e = np.maximum(want - d, 0.0)[:, None] * side * N; e[0] = e[-1] = 0; h = max(np.median(np.diff(s)), 1e-9)
        e = gaussian_filter1d(e, 1.0 * SP / h, axis=0, mode='nearest'); e *= (1 - np.exp(-(t / (0.8 * SP)) ** 2))[:, None]; X = X + e
    return X


def spread(P, z, B, tw, moved, amount):
    """push() for the faces of a whole diagram: moved[i] is 0 (red) or 1 (blue), the strand that moves in the face i"""
    L = name(look(P, z, B, tw), spread.ends)
    for part in (1.0, 0.75, 0.5, 0.25, 0.0):
        Q = P.copy()
        for i, mv in enumerate(moved):
            if mv is None or amount[i] <= 0 or part == 0:
                continue
            q, idx = L[mv]['edges'][i]; f = L[1 - mv]['edges'][i][0]; f = f if np.linalg.norm(f[0] - q[0]) < np.linalg.norm(f[-1] - q[0]) else f[::-1]
            Q[idx] = push(q, f, GAPW * amount[i] * part)[1:-1]
        if part > 0:
            for t in {mv for i, mv in enumerate(moved) if mv is not None and amount[i] > 0}:
                w = L[t]['mask'].astype(float); w = gaussian_filter1d(w, 3, mode='wrap') * w * max(amount) * 0.45
                for _ in range(ROUND):
                    Q = Q + w[:, None] * ((np.roll(Q, 1, 0) + np.roll(Q, -1, 0)) / 2 - Q)
        try:
            if A.iso_ok(Q, z, B):
                return Q, z, L, part
        except Exception:
            pass
        ex = extract(Q, z)
        if ex['n'] == B[0]:
            zz = zprofile(Q, ex['passes'], ex['total'])
            if A.iso_ok(Q, zz, B):
                return Q, zz, L, part
    raise RuntimeError('another diagram')


def make2(g, open_, slide):
    """ribbon.make with separate parameters for the opening and for the sliding"""
    return R.make(g, 0.5 * open_ if slide <= 0 else 0.5 + 0.5 * slide, 0.0)


def fit(P, pad=70.0, area=None):
    x0, y0, x1, y1 = V.Camera().area; lo, hi = P.min(0), P.max(0); return (lo + hi) / 2, min((x1 - x0) / (hi[0] - lo[0]), (y1 - y0) / (hi[1] - lo[1]))


def main(k, F, raw, C):
    T = f'Move {k}  '; I = [i for i, r in enumerate(F) if r['meta'][0][0].startswith(T)]; i0 = I[0]; ic = next(i for i in I if bits(F[i]['cut'], len(F[i]['P'])).any())
    J = [i for i, r in enumerate(raw) if r['meta'][0][0].startswith(T)]; j0 = J[0]; B, tw, kk = C['steps'][k - 1]['twist']
    P0, z0 = raw[j0 - 1]['P'].astype(float), raw[j0 - 1]['z'].astype(float); st, P2, z2 = R.pull_in(P0, z0, B, tw)
    # the ribbon, as in the old scene
    jr = next(j for j in J if raw[j].get('rings') and 'dotted' in raw[j]['meta'][1][0]); prev = raw[jr - 1]; relax = [j for j in range(j0, jr) if not raw[j]['meta'][0][0].startswith(T)]
    if relax:
        P2, z2 = prev['P'].astype(float), prev['z'].astype(float)
    g = R.region(P2, z2, B, tw); assert R.shape(g, B[0]); X = make2(g, 1, 1)[0]; dist = lambda i: np.abs(X - F[i]['P']).max() if len(X) == len(F[i]['P']) else 9
    ic = min(range(ic - 14, ic), key=lambda i: (round(dist(i) / SP, 4), -i)); err = dist(ic); ic += 1      # the turn starts at the frame ic (the first few of them show no cut yet)
    print(f'move {k}: {len(st)} states, relax {len(relax)}, difference from the old last state {err:.1e}', flush=True); assert err < 0.01 * SP
    base = {q: v for q, v in F[ic - 1].items()}; out = []
    def add(P, z, red, blue, glow=0.0, ring=0.0, sub=S1):
        r = dict(base); r['P'], r['z'] = P.astype(np.float32), z.astype(np.float32); h = red | blue; r['hl'], r['hl2'] = np.packbits(h), np.packbits(blue); r['cut'] = np.packbits(np.zeros(len(P), bool)) if base['cut'] is not None else None
        r['glow'], r['glow_a'] = (np.packbits(h), float(glow)) if glow > 0.01 else (None, 0.0); r['rings'] = [(base['rings'][0][0], base['rings'][0][1], float(ring))] if ring > 0.01 else []
        r['tint'], r['tint_a'] = None, 0.0; r.pop('arrows', None); r['meta'] = (base['meta'][0], sub, *base['meta'][2:]); out.append(r)
    # colours: from the ribbon back to the first state
    ends = np.array([(g['A'][0]), (g['A'][-1])]); seq = [(P, z) for P, z, _, _ in st] + [(raw[j]['P'].astype(float), raw[j]['z'].astype(float)) for j in relax]
    names = []
    for P, z in [(P2, z2)] + seq[::-1]:
        L = name(look(P, z, B, tw), ends); ends = L[0]['ends']; names.append(ends)
    names = names[1:][::-1]; e0 = names[0] if names else ends; L0 = name(look(P0, z0, B, tw), e0); e0 = L0[0]['ends']
    # which strand moves in which face, and how far: from the lists of states
    groups = []
    for q in range(len(st)):
        if q == 0 or st[q][3] == 0.0:
            groups.append([])
        groups[-1].append(q)
    moved = [None] * (len(tw) - 1); face = []; who = []
    for gr in groups:
        Pa, za, m, _ = st[gr[0]]; spread.ends = names[gr[0]]; L = name(look(Pa, za, B, tw), names[gr[0]]); hit = [(np.isin(np.arange(len(Pa)), L[s]['edges'][i][1]) & m).sum() for s in (0, 1) for i in range(len(moved))]
        w = int(np.argmax(hit)); s, i = divmod(w, len(moved)); face.append(i); who.append(s)
    print('   faces', face, 'moved', who, 'steps/SP', [round(st[gr[-1]][3] / SP, 1) for gr in groups])
    s0 = fit(P0)[1]; low = 1.0
    # 1. the two strands get their colours
    for j in range(30):
        add(P0, z0, L0[0]['mask'], L0[1]['mask'], glow=0.85 * math.sin(math.pi * min(1.0, (j + 1) / 28)) ** 0.7 if j < 27 else 0.0)
    # 2. the faces become narrow, one after the other
    amount = [0.0] * len(moved)
    snaps = 0
    for gr, i, w_ in zip(groups, face, who):
        again = moved[i] is not None and moved[i] != w_; old = list(moved); moved[i] = w_      # again: now the other strand moves in the same face
        L_ = np.array([st[q][3] for q in gr]); L_ = L_ - L_[0]; n = int(np.clip(1.35 * L_[-1] * s0 / 11.0, 26, 110))
        for j in range(n):
            u = ease((j + 1) / n); x = L_[-1] * u; q = min(int(np.searchsorted(L_, x, 'right')) - 1, len(gr) - 2) if len(gr) > 1 else 0; amount[i] = 1.0 if again else ease(u / 0.6); near = []
            for t in ([gr[q], gr[q + 1]] if len(gr) > 1 else [gr[q]]):          # the two states next to this moment, with the distance kept
                spread.ends = names[t]; near.append(spread(st[t][0], st[t][1], B, tw, moved, amount)); low = min(low, near[-1][3])
                if again:                                       # the distance is handed over from one strand to the other
                    o_ = spread(st[t][0], st[t][1], B, tw, old, amount); near[-1] = ((1 - u) * o_[0] + u * near[-1][0],) + near[-1][1:]
            f = (x - L_[q]) / max(L_[q + 1] - L_[q], 1e-12) if len(gr) > 1 else 0.0; P, z, L, _ = near[0]
            if len(near) > 1:
                a, b = near; ok = len(a[0]) == len(b[0]) and np.abs(a[0] - b[0]).max() < 12 * SP
                if ok:
                    P = (1 - f) * a[0] + f * b[0]; ok = A.iso_ok(P, z, B)
                if not ok:
                    P, z, L, _ = a if f < 0.5 else b; snaps += 1
            add(P, z, L[0]['mask'], L[1]['mask'])
    # 3. room around them (move 16)
    for c, j in enumerate(relax[::1]):
        spread.ends = names[len(st) + c]; P, z, L, part = spread(raw[j]['P'].astype(float), raw[j]['z'].astype(float), B, tw, moved, amount); low = min(low, part); add(P, z, L[0]['mask'], L[1]['mask'], sub=S1b)
    n1 = len(out)
    # 4. the ribbon: both strands move to its two sides
    g2 = dict(g); ci = np.searchsorted(g['ell'], g['li']); 
    for i, mv in enumerate(moved if g['fa'] else moved[::-1]):
        if mv is not None and max(amount) > 0:
            a, b = int(ci[i]), int(ci[i + 1]); K = ('A', 'B'); q = push(g[K[mv]][a:b + 1], g[K[1 - mv]][a:b + 1], GAPW * max(amount)); w = g2[K[mv]].copy(); w[a:b + 1] = q; g2[K[mv]] = w
    def rib(o, s):
        P, z, h, _ = make2(g2, o, s); b = g2['second']; return P, z, h & ~b, b
    for j in range(24):
        o = ease((j + 1) / 24); P, z, a, b = rib(o, 0.0); it = int(round(40 * (1 - o)))      # the corners are round from the start, as in 2.
        for m_ in ((a, b)[t] for t in {mv for mv in moved if mv is not None}):
            w = gaussian_filter1d(m_.astype(float), 5, mode='wrap') * m_ * 0.45 * max(amount)
            for _ in range(it):
                P = P + w[:, None] * ((np.roll(P, 1, 0) + np.roll(P, -1, 0)) / 2 - P)
        add(P, z, a, b, sub=S1b if relax else S1)
    n2 = len(out)
    # 5. the crossings slide into the circle
    h = 0.62 * g['R']; tgt = g['lc'] - h + (np.arange(kk) + 0.5) / kk * 2 * h; far = np.abs(tgt - g['li']).max() * s0; late = min(ic + 45, I[-1]); ce, se = F[late]['c'].copy(), float(F[late]['s']); close = far < 400; n = int(np.clip(1.2 * far * (se / s0 if close else 1) / 11.0, 48, 150))
    for j in range(8):
        P, z, a, b = rib(1.0, 0.0); add(P, z, a, b, ring=ease((j + 1) / 10), sub=S2)
    for j in range(n):
        P, z, a, b = rib(1.0, ease((j + 1) / n)); add(P, z, a, b, ring=ease((j + 9) / 10), sub=S2)
    for j in range(12):
        add(P, z, a, b, ring=1.0, sub=S2)
    print(f'   frames: old {ic - i0}, new {len(out)} (narrow until {n1}, slide {n2 + 8}..{n2 + 8 + n}, {far:.0f} px); smallest share of the distance {low}, {snaps} frames without interpolation', flush=True)
    # every new frame shows the same diagram
    for q, r in enumerate(out):
        P, z = r['P'].astype(float), r['z'].astype(float); ex = extract(P, z); assert ex['n'] == B[0] and A.iso_ex(ex, B), ('another diagram', q, ex['n'])
    # the view: both strands, then the circle; at rest before the cut
    before = F[i0 - 1]; c0, sc0 = before['c'].copy(), float(before['s'])
    RG = g['c'] + 1.12 * g['R'] * 1.04 * np.array([[-1, -1], [1, 1]])        # the circle lies in the view, too
    Q = np.vstack([r['P'][bits(r['hl'], len(r['P']))] for r in out[:n2 + 8 + n][::3]]); Q = np.vstack([Q, RG]); lo, hi = Q.min(0), Q.max(0); pad = 0.07 * (hi - lo).max() + 1.5 * SP; c1, s1 = V.Camera().target(lo - pad, hi + pad)
    s1 = min(s1, se); s1 = max(s1, min(fit(np.vstack([r['P'] for r in out[::10]] + [RG]))[1], sc0)); m = len(out); z0_, z1 = (n1 - 8, n2 + 14) if close else (min(n2 + 8 + int(0.62 * n), m - 53), m - 5)
    W = np.vstack([r['P'] for r in out[:n2:5]] + [RG]); wl, wh = W.min(0), W.max(0); a_ = V.Camera().area; hv = np.array([a_[2] - a_[0], a_[3] - a_[1]]) / 2 / s1; c1 = np.where(wh - wl <= 2.1 * hv, (wl + wh) / 2, np.clip(c1, wl + hv - 2 * SP, wh - hv + 2 * SP))
    keys = []
    for j in range(m):
        u = ease((j + 1) / 34); v = ease((j - z0_) / (z1 - z0_)); s = (sc0 ** (1 - u) * s1 ** u) ** (1 - v) * se ** v; c = (1 - u) * c0 + u * c1
        w = v if abs(se / s1 - 1) < 0.02 else (1 / s1 - 1 / s) / (1 / s1 - 1 / se) if j > z0_ else 0.0; c = c + w * (ce - c); keys.append((c, s)); out[j]['c'], out[j]['s'] = np.asarray(c), float(s)
    tail = [dict(r) for r in F[ic:]]
    for j, r in enumerate(tail):
        if ic + j < late:
            r['c'], r['s'] = ce.copy(), se
    # the small picture of the whole diagram: shown while a part lies outside the view
    al = []
    for r in out:
        q = V.Camera(); q.c, q.s = r['c'], r['s']; X_ = q.T(r['P'].astype(float)); x0, y0, x1, y1 = q.area; al.append(float(X_[:, 0].min() < x0 - 45 or X_[:, 0].max() > x1 + 45 or X_[:, 1].min() < y0 - 45 or X_[:, 1].max() > y1 + 45))
    al = np.r_[np.full(20, float(before['inset'])), al, np.full(20, float(tail[late - ic]['inset']))]; al = np.clip(gaussian_filter1d(al, 4.0), 0, 1)[20:-20]
    for r, a in zip(out, al):
        r['inset'] = float(a) if a > 0.03 else 0.0
    for j in range(late - ic):
        tail[j]['inset'] = float(tail[late - ic]['inset'])
    return F[:i0] + out + tail


if __name__ == '__main__':
    src, dst = sys.argv[1:3]; ks = list(map(int, sys.argv[3:])) or [5, 10, 11, 14, 15, 16]; os.makedirs(dst, exist_ok=True); C = pickle.load(open('chain16.pkl', 'rb'))
    for k in range(18):
        if k in ks:
            F = main(k, pickle.load(open(f'{src}/part_{k:02d}.pkl', 'rb')), pickle.load(open(f'{RAW}/part_{k:02d}.pkl', 'rb')), C); pickle.dump(F, open(f'{dst}/part_{k:02d}.pkl', 'wb'), protocol=5)
        elif not os.path.exists(f'{dst}/part_{k:02d}.pkl'):
            shutil.copy(f'{src}/part_{k:02d}.pkl', dst)
