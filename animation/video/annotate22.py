"""Directions of the strands: arrows on the two strands of every 4-move, and the words "parallel" / "antiparallel".

    python3 annotate16.py INDIR OUTDIR        # INDIR/part_NN.pkl -> OUTDIR/part_NN.pkl

The direction of the knot is the order of the points of the drawn curve; whether a 4-move is parallel is read off this curve and
compared with rows16.pkl (computed from the sequence).  The curves are not changed."""
import sys, os, pickle, math, re
import numpy as np
import fastgeom
import swapfill

src, dst = sys.argv[1:]; os.makedirs(dst, exist_ok=True)
TYPE = {r['i']: r['typ'] for r in pickle.load(open('rows16.pkl', 'rb'))}
WORD = {'par': (('parallel 4-move', '平行な 4-move'), (0.05, 0.45, 0.42)), 'anti': (('antiparallel 4-move', '反平行な 4-move'), (0.47, 0.22, 0.62))}
unit = lambda v: v / max(np.linalg.norm(v), 1e-12)


def runs(m):
    """the piece of the curve on which the mask holds: (first index, last index + 1), the indices taken modulo n"""
    n = len(m); a = np.flatnonzero(m & ~np.roll(m, 1)); assert len(a) == 1, len(a); a = int(a[0]); return a, a + int(m.sum())


def walk(P, i, sg, skip, away):
    """follow the curve from the vertex i in the direction sg until away(point) holds; returns the point and the direction of the knot there"""
    n = len(P); step = 0.002 * np.ptp(P, axis=0).max(); q = P[i % n]; j = i; out = []
    while len(out) < 4000:
        t = P[(j + sg) % n]; L = np.linalg.norm(t - q)
        for u in np.arange(step, L, step):
            out.append((q + (t - q) * u / L, sg * unit(t - q)))
        q = t; j += sg
        if out and away(out[-1][0]) and len(out) > skip:
            break
    return out


def places(r):
    """two places on each strand, before and after the twist region, away from the crossings: (point, direction, colour)"""
    P = r['P'].astype(float); n = len(P); h = np.unpackbits(r['hl'], count=n).astype(bool); b = np.unpackbits(r['hl2'], count=n).astype(bool); s = r['s']
    I, T, J, U = fastgeom.intersections(P); X = P[I] + T[:, None] * (P[(I + 1) % n] - P[I]) if len(I) else np.zeros((0, 2)); res = []
    if r.get('marks'):
        C = np.array([m[0] for m in r['marks']]); R = [min(max(m[1] * s, 38.0), 62.0) / s for m in r['marks']]; rad = max(R)
        dist = lambda p: np.linalg.norm(C - p, axis=1).min() - rad
    else:
        c, rad = np.asarray(r['rings'][0][0], float), float(r['rings'][0][1]); dist = lambda p: np.linalg.norm(p - c) - rad
        if r.get('outline') is not None:                          # the disk is drawn as a dotted line around the twist region
            from matplotlib.path import Path
            from scipy.spatial import cKDTree
            O = r['outline'][0].astype(float); pa, tr = Path(O), cKDTree(O); dist = lambda p: tr.query(p)[0] * (-1 if pa.contains_point(p) else 1)
    for m, col in ((h & ~b, 1), (b, 2)):
        a0, a1 = runs(m); mid = (a0 + a1) // 2
        if not r.get('marks'):                                    # the vertex nearest to the centre of the disk
            mid = min(range(a0, a1), key=lambda i: np.linalg.norm(P[i % n] - c))
        for sg in (-1, 1):
            if r.get('marks'):                                    # start at the crossing at this end of the piece
                at = sorted(min(range(a0, a1), key=lambda i: np.linalg.norm(P[i % n] - q)) for q in C); mid = at[0] if sg < 0 else at[-1]
            W = walk(P, mid, sg, 5, lambda p: dist(p) * s > 95); D = np.array([dist(p) * s for p, _ in W]); last = np.flatnonzero(D < 0).max() if (D < 0).any() else -1
            best = None
            for k in range(last + 1, len(W)):
                if not 24 <= D[k] <= 95:
                    continue
                p = W[k][0]; o = [np.linalg.norm(X - p, axis=1).min() * s if len(X) else 99.0]; v = min(o[0], 34.0) - 0.12 * D[k]
                if best is None or v > best[0]:
                    best = (v, W[k][0], W[k][1], col, o[0])
            res.append(best)
    return res


def nearest(P, p, d, other):
    """the point of the closed curve nearest to p at which the direction is close to d; not on the other strand"""
    Q = np.roll(P, -1, 0); v = Q - P; L2 = np.maximum((v * v).sum(1), 1e-18); t = np.clip(((p - P) * v).sum(1) / L2, 0, 1); C = P + t[:, None] * v
    e = np.linalg.norm(C - p, axis=1) + np.where((v @ d) / np.sqrt(L2) > 0.3, 0, 1e9) + 1e9 * other; i = int(np.argmin(e)); return C[i], v[i] / math.sqrt(L2[i]), e[i]


seen = miss = 0; shown = {}
HEAD = ('4-move: ', '4-move：')
for k in range(18):
    rec = pickle.load(open(f'{src}/part_{k:02d}.pkl', 'rb'))
    if 1 <= k <= 16:
        word, col = WORD[TYPE[k]]; T = [r for r in rec if r.get('hl2') is not None]; swap = bool(T[0].get('marks'))
        for r in rec:                                              # the caption of the 4-move
            title, sub, right, badge = r['meta']
            if badge is not None and badge[0][0] == '4-move':
                r['meta'] = (tuple(t.replace(h, '') for t, h in zip(title, HEAD)), sub, right, (word, col))
        if swap:                                                   # the coloured pieces go through the whole disks (swapfill.py)
            assert all(r.get('marks') for r in T), k
            mv_, need_ = swapfill.reach(T); print(k, 'swap: the colour of the strands is carried on by', [round(x) for x in mv_], 'px, to %.0f px from the centres of the disks' % need_, flush=True)
        ok = [r for r in T if swap or (r['rings'] and r['rings'][0][2] > 0.9 and (r['cut'] is None or not np.unpackbits(r['cut']).any()))]
        cutf = [j for j, r in enumerate(T) if r['cut'] is not None and np.unpackbits(r['cut']).any()]
        j0 = 0 if swap else cutf[0] - 3                            # the band is straight, and all crossings are inside the disk
        A = places(ok[0] if swap else T[j0]); assert all(A), (k, A); prev = [(a[1], a[2]) for a in A]; two = [np.mean([a[2] for a in A if a[3] == c], 0) for c in (1, 2)]
        pts = {c: [a[1] for a in A if a[3] == c] for c in (1, 2)}; ax = [unit(p[1] - p[0]) for p in (pts[1], pts[2])]      # from the first to the second place in the direction of the knot
        cs = float(ax[0] @ ax[1])
        if T[j0].get('outline') is not None:                       # a bent region: compare the ends of the two strands instead
            r_ = T[j0]; P_ = r_['P'].astype(float); n_ = len(P_); h_ = np.unpackbits(r_['hl'], count=n_).astype(bool); b_ = np.unpackbits(r_['hl2'], count=n_).astype(bool)
            (p0, p1), (q0, q1) = ((P_[runs(m_)[0] % n_], P_[runs(m_)[1] % n_]) for m_ in (h_ & ~b_, b_)); d_ = lambda x, y: np.linalg.norm(x - y); u_, v_ = d_(p0, q0) + d_(p1, q1), d_(p0, q1) + d_(p1, q0); cs = (v_ - u_) / (u_ + v_)
        th = 0.2 if T[j0].get('outline') is not None else 0.3
        assert (cs > th) == (TYPE[k] == 'par') and (cs < -th) == (TYPE[k] == 'anti'), (k, cs, TYPE[k])
        N = len(T); worst = 0.0
        order = range(N) if swap else list(range(j0, N))
        for j in order:
            r = T[j]; al = min(1.0, (j + 1 - 8) / 12, (N - j) / 12) if swap else min(1.0, (j - j0 + 1) / 10, (N - j) / 12)
            if al <= 0:
                continue
            P = r['P'].astype(float); new = []; n = len(P); h = np.unpackbits(r['hl'], count=n).astype(bool); b = np.unpackbits(r['hl2'], count=n).astype(bool)
            other = {1: b, 2: h & ~b}
            for (p, d), a in zip(prev, A):
                q, e, dd = nearest(P, a[1], a[2], other[a[3]]); new.append((q, e)); worst = max(worst, np.linalg.norm(q - a[1]) * r['s'])
            r['arrows'] = [((float(p[0]), float(p[1])), (float(d[0]), float(d[1])), a[3], float(al)) for (p, d), a in zip(new, A)]
        print(k, TYPE[k], 'swap' if swap else 'twist', 'cos %.2f' % cs, 'distance to the next crossing (px):', [round(a[4]) for a in A], 'largest shift (px): %.1f' % worst, flush=True)
    if k == 17:
        for r in rec:
            t, sub, right, badge = r['meta']
            r['meta'] = (t, (sub[0].replace('After 16 four-moves,', 'After 16 four-moves (8 parallel and 8 antiparallel),'), sub[1].replace('16 回の 4-move で', '16 回の 4-move（平行 8 回，反平行 8 回）で')), right, badge)
    for r in rec:                                                  # an arc that moves behind the diagram is drawn in blue
        t, sub, right, badge = r['meta']
        if 'lies at the bottom' in t[0]:
            assert sub[0].startswith('The red arc') and sub[1].startswith('赤い弧'); r['under'] = True
            r['meta'] = (t, (sub[0].replace('The red arc', 'The blue arc').replace('slide below', 'slide behind'), sub[1].replace('赤い弧', '青い弧').replace('図式の下を', '図式の奥を')), right, badge)
        elif 'lies on top' in t[0]:
            r['meta'] = (t, (sub[0].replace('slide above', 'slide in front of'), sub[1].replace('図式の上を', '図式の手前を')), right, badge)
    i = 0                                                         # the new place of the arc, for every frame of an arc move
    while i < len(rec):
        if rec[i]['tint'] is None:
            i += 1; continue
        j = i
        while j < len(rec) and rec[j]['tint'] is not None and rec[j]['meta'] == rec[i]['meta']:
            j += 1
        e = rec[j - 1]; n = len(e['P']); h = np.unpackbits(e['hl'], count=n).astype(bool); a0, a1 = runs(h); new = e['P'][np.arange(a0, a1 + 1) % n]
        for q in rec[i:j]:
            hq = np.unpackbits(q['hl'], count=len(q['P'])).astype(bool); restq, reste = q['P'][~hq], e['P'][~h]
            if len(restq) == len(reste) and np.abs(restq - reste).max() < 1e-3 * np.ptp(e['P'], axis=0).max():
                q['goal'] = new; seen += 1
            else:
                miss += 1
        i = j
    past = False; last = None
    for r in rec:                                                  # which rows of the legend, how far we are, and the kind of the arc move
        t, sub, right, badge = r['meta']; b = None if badge is None else badge[0][0]
        r['mode'] = 'explain' if r.get('explain') else 'behind' if r.get('under') else 'front' if b == 'Reidemeister' else ('swap' if r.get('marks') else 'twist') if b and '4-move' in b else 'plain'
        r['done'] = -1 if k == 0 else min(k, 16) - (1 if k <= 16 and not (b and '4-move' in b) else 0); r['now'] = bool(b and '4-move' in b)
        if b == 'Reidemeister' and k == 17:                       # the last moves are Reidemeister moves of type II and I
            pass
        elif b == 'Reidemeister' and 'other side' in t[0]:        # not one of the 37 arc moves: the diagram on the sphere does not change
            badge = (('outer arc', '外側の弧'), (0.80, 0.18, 0.16)); right = tuple(x[re.search('crossings|交点', x).start():] for x in right)
        elif b == 'Reidemeister':
            badge = (('arc move: behind', '弧の移動：奥側'), (0.02, 0.47, 0.86)) if r.get('under') else (('arc move: in front', '弧の移動：手前側'), (0.80, 0.18, 0.16))
            right = ('arc move ' + right[0], '弧の移動 ' + right[1])
        elif r['mode'] in ('swap', 'twist'):
            right = (right[0], '第 ' + right[1].replace(' / 16', ' 手 / 16 手'))
        past = past or r['now']                                    # after the 4-move, it counts as done
        if past and not r['now']:
            r['done'] = min(k, 16)
        if badge is not None and badge[0][1] == '整形':             # planar changes: only the number of crossings of the picture that is drawn
            c = len(fastgeom.intersections(r['P'].astype(float))[0]); right = (f'crossings {c}', f'交点 {c}'); shown.setdefault(k, []).append(c)
        r['meta'] = (t, sub, right, badge)
    pickle.dump(rec, open(f'{dst}/part_{k:02d}.pkl', 'wb'), protocol=5)
print('frames with the new place of the arc:', seen, 'without:', miss)
print({k: [c for i, c in enumerate(v) if i == 0 or c != v[i - 1]] for k, v in shown.items()})
