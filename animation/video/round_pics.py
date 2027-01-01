"""round_pics.py UNI OUT: the corners of the pictures are rounded.

UNI (of union.py / switch_ends.py) has the pictures X_r, ..., X_0 of a part: two consecutive pictures differ in one arc.  A corner of a
picture is seen as long as the picture stands (also through the 4-move, if it is in the last picture), and a corner at an end of an arc
makes the arc fold about its end while it moves.  Here every corner of every picture is replaced by a course without a corner: a piece
of the curve around the corner (up to 5.5 SP to each side, or to one side only) is replaced by arcs of a circle and a straight piece that
leave and reach the curve in its direction (the largest circle that is possible).

The pictures are treated as curves of their own.  A new piece is put into every picture that runs along the whole old piece, so a corner
that two pictures share is rounded in the same way in both.  A picture that runs along a part of the old piece only (this is so at the
end of an arc: the other picture of this arc move leaves the piece there) keeps its course; then the arc of this move gets longer by the
part of the new piece on the rest of the curve, and both its courses leave the rest in its direction (like a switch of a railway).

A new piece is taken only if
  - every picture that gets it keeps its diagram, its room (or the room FLOOR) and its smallest crossing angle (or 40 degrees);
  - every two consecutive pictures still differ in one piece only, this piece passes its crossings as before (all over or all under),
    and it ends at least GMIN SP before the next crossing of the rest (or as far as before)."""
import sys, os, pickle, numpy as np
UNI, OUT = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0], 'rev_tmp']; os.makedirs('rev_tmp', exist_ok=True)
import anim_local as L
from anim_local import SP
from anim_tight import quality
import guided as GD
import bclib as B, tight as TG, straight as W
from geom import extract, cumlen
from scipy.spatial import cKDTree
env = lambda k, d: float(os.environ.get(k, d))
TH, GOAL, GMIN, AMIN, WCH = env('RPTH', '30'), env('RPGOAL', '10'), env('RPGMIN', '0.7'), env('SWAMIN', '40'), 0.5   # a corner: turn over TH between the chords of WCH SP
FLOOR = np.array([env('RDSS', '1.3'), env('RDCC', '2.0'), env('RDX', '1.3')]); NTRY = int(env('RPTRY', '70')); FREEZE = bool(os.environ.get('SWFREEZE')); VERB = bool(os.environ.get('RPVERB'))
TOL = 0.05 * SP; H = 0.03; CTOL = 0.1 * SP
u = pickle.load(open(UNI, 'rb')); g = u['g']; pics = [(np.asarray(P, float) / g, np.asarray(z, float)) for P, z in u['pics']]; r_ = len(pics) - 1; name = lambda mm: 'X%d' % (r_ - mm)
unit = lambda v: v / max(1e-12, np.linalg.norm(v))
clen = lambda Q: np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]
def pt(Q, S, x): return np.stack([np.interp(x, S, Q[:, 0]), np.interp(x, S, Q[:, 1])], -1)
def fine(Q, h=H):
    S = clen(Q); m = max(2, int(S[-1] / (h * SP)) + 1); return pt(Q, S, np.linspace(0, S[-1], m))
def closed(P): return fine(np.vstack([P, P[:1]]))[:-1]            # the closed curve, points 0.03 SP apart (the first point is not repeated)
def qual(p):
    d = quality(p[0] * g, p[1], SP * g); return np.array([d['dss'], d['dcc'], d['dx']])
def turn_closed(C, w=WCH):
    k = int(round(w / H)); a = C - np.roll(C, k, 0); b = np.roll(C, -k, 0) - C
    return np.degrees(np.arccos(np.clip((a * b).sum(1) / np.maximum(1e-12, np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)), -1, 1)))
def turn_open(Q, w=WCH):
    S = clen(Q); x = np.arange(w * SP, S[-1] - w * SP, 0.1 * SP)
    if len(x) == 0: return 0.0
    a, b, c = pt(Q, S, x - w * SP), pt(Q, S, x), pt(Q, S, x + w * SP); v1, v2 = b - a, c - b
    return float(np.degrees(np.arccos(np.clip((v1 * v2).sum(1) / np.maximum(1e-12, np.linalg.norm(v1, axis=1) * np.linalg.norm(v2, axis=1)), -1, 1))).max())
def corners(P):
    """the corners of the closed curve: (index on the fine curve, turn), the sharpest first; two corners are at least 1 SP apart"""
    C = closed(P); t = turn_closed(C); out = []; n = len(C); m = int(1.0 / H)
    for j in np.argsort(-t):
        if t[j] <= TH: break
        if all(min((j - k) % n, (k - j) % n) > m for k, _ in out): out.append((int(j), float(t[j])))
    return C, out
def dubins(p0, t0, p1, t1, rho, step=H):
    """the shortest course from p0 (direction t0) to p1 (direction t1) that nowhere turns more tightly than a circle of radius rho (SP).
    Returns (points, total turning in degrees) or None"""
    r = rho * SP; D = p1 - p0; d = np.linalg.norm(D) / r; th = np.arctan2(D[1], D[0]); al = (np.arctan2(t0[1], t0[0]) - th) % (2 * np.pi); be = (np.arctan2(t1[1], t1[0]) - th) % (2 * np.pi)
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
        pts = [p0.copy()]; h = np.arctan2(t0[1], t0[0]); x = p0.copy()
        for ch, ln in zip(typ, (a_, b_, c_)):
            n_ = max(1, int(np.ceil(ln * r / (step * SP))))
            for _ in range(n_):
                ds = ln * r / n_
                if ch == 'S': x = x + ds * np.array([np.cos(h), np.sin(h)])
                else:
                    sg = 1.0 if ch == 'L' else -1.0; dh = sg * ds / r; x = x + 2 * r * np.sin(abs(dh) / 2) * np.array([np.cos(h + dh / 2), np.sin(h + dh / 2)]); h += dh
                pts.append(x.copy())
        if np.linalg.norm(pts[-1] - p1) > 1e-6 * SP + 1e-9: continue
        tot = (a_ + b_ + c_) * r
        if best is None or tot < best[0]: best = (tot, np.array(pts), float(np.degrees(a_ + c_)))
    return None if best is None else best[1:]
def splice(Pm, old, new):
    """the picture Pm with the piece old replaced by new, if Pm runs along the whole of old; None if it does not have the piece, a text if
    it has only a part of it"""
    So = clen(old); Lo = So[-1]; d, k = cKDTree(old).query(Pm); n = len(Pm); h = np.median(np.linalg.norm(np.diff(Pm, axis=0), axis=1))
    cov = cKDTree(closed(Pm)).query(old)[0] < CTOL                 # the points of the piece that lie on the picture (the picture as a curve: its points are not those of the piece)
    if not cov.any(): return None
    if not cov.all(): return 'part' if cov.mean() > 0.02 else None
    inq = (d < CTOL) & (So[k] > 0.02 * SP) & (So[k] < Lo - 0.02 * SP)
    if not inq.any(): return None
    if inq.all(): return 'all'
    s0 = int(np.where(~inq)[0][0]); runs = []; i = 0
    while i < n:
        if not inq[(s0 + i) % n]: i += 1; continue
        j = i
        while j < n and inq[(s0 + j) % n]: j += 1
        runs.append([(s0 + x) % n for x in range(i, j)]); i = j
    runs.sort(key=len); order = runs[-1]
    if any(len(r) > 2 for r in runs[:-1]): return 'meets the piece more than once'
    if len(order) <= 2 and Lo > 4 * h: return None                 # (another strand that crosses the piece)
    par = So[k[order]]; lo, hi = par.min(), par.max()
    if hi - lo < min(0.5 * SP, 0.25 * Lo): return None            # the picture only touches an end of the piece
    fwd = par[-1] > par[0]; Sn = clen(new); m = max(1, int(round(Sn[-1] / h))); ins = pt(new, Sn, np.linspace(0, Sn[-1], m + 1))
    if not fwd: ins = ins[::-1]
    a, b = (order[0] - 1) % n, (order[-1] + 1) % n                 # the neighbours that stay
    if np.linalg.norm(ins[0] - Pm[a]) < 0.5 * h: ins = ins[1:]
    if len(ins) and np.linalg.norm(ins[-1] - Pm[b]) < 0.5 * h: ins = ins[:-1]
    keep = [(b + i) % n for i in range((a - b) % n + 1)]          # from b round to a
    out = np.vstack([Pm[keep], ins])
    return np.roll(out, -keep.index(0), axis=0) if 0 in keep else out
def pair(pb, pa):
    """the arc move from the picture pb to the picture pa, as the generator finds it: the points of pb that are not on pa.
    Returns None (no arc) or a dict: other (points off pa outside the longest run), L (SP), kinds (how the run passes its crossings),
    gaps (SP from the two ends of the run to the next crossing of the rest)"""
    (Pb, zb), (Pa, za) = pb, pa; par, _ = B.locate(Pa, Pb, 0.12 * SP, True, 4); on = ~np.isnan(par); n = len(Pb)
    if on.all() or not on.any(): return None
    s0 = int(np.argmax(on)); idx = (s0 + np.arange(n)) % n; f = on[idx]; runs = []; i = 0
    while i < n:
        if f[i]: i += 1; continue
        j = i
        while j < n and not f[j]: j += 1
        runs.append((i, j)); i = j
    runs.sort(key=lambda t: t[0] - t[1]); i0, j0 = runs[0]; other = sum(j - i for i, j in runs[1:]); ia = idx[i0 - 1]; ib = idx[j0 % n] if j0 < n else idx[0]
    S, _ = cumlen(Pb); tot = S[-1]; lo, hi = S[ia], S[ib]; ln = (hi - lo) % tot; ps = extract(Pb, zb)['passes']; rel = np.array([(p[0] - lo) % tot for p in ps]); kinds = sorted({p[2] for p, x in zip(ps, rel) if 1e-9 < x < ln - 1e-9})
    out_ = rel[rel >= ln - 1e-9] - ln; back = tot - rel[(rel > ln) | (rel <= 1e-9)]
    return dict(other=other, L=ln / SP, kinds=kinds, gaps=(float(back.min()) / SP if len(back) else 99.0, float(out_.min()) / SP if len(out_) else 99.0), ends=(Pb[ia], Pb[ib]))
def pairs_ok(new, base):
    """every arc move that a changed picture takes part in is still one arc move"""
    for i in range(r_ - 1, -1, -1):                                  # from pics[i + 1] to pics[i]
        if i not in new and i + 1 not in new: continue
        pb, pa = new.get(i + 1, pics[i + 1]), new.get(i, pics[i]); q = pair(pb, pa); q2 = pair(pa, pb); b0, b2 = base[i]
        if q is None or q2 is None: return 'arc %d: no arc' % (r_ - i)
        if q['other'] > b0['other'] or q2['other'] > b2['other']: return 'arc %d: the pictures differ in more than one piece' % (r_ - i)
        k0 = set(b0['kinds']) | set(b2['kinds']); k1 = set(q['kinds']) | set(q2['kinds'])
        if len(k1) > 1 or (k0 and k1 - k0): return 'arc %d: the longer arc would pass a crossing the other way' % (r_ - i)
        for x, y in ((q, b0), (q2, b2)):
            # an end of the new arc is compared with the nearer end of the old one
            for e_, g_ in zip(x['ends'], x['gaps']):
                j = int(np.argmin([np.linalg.norm(e_ - o) for o in y['ends']]))
                if g_ < min(GMIN, y['gaps'][j]) - 1e-6: return 'arc %d: its end would be %.2f SP from a crossing of the rest' % (r_ - i, g_)
    return None
def attempt(mm, C, j, t0, base, single=None):
    """candidates for the corner at the fine point j of the picture mm; the first that passes all tests is returned: (new pictures, text)"""
    n = len(C); LL = (0.09, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.5); RH = (8.0, 6.0, 4.5, 3.5, 2.8, 2.2, 1.8, 1.4, 1.1, 0.9, 0.7); cands = []
    ctx = int(1.2 / H); tg = int(0.3 / H)
    for l1 in LL:
        for l2 in LL:
            if l1 < 0.1 and l2 < 0.1: continue
            ja, jb = j - int(round(l1 / H)), j + int(round(l2 / H)); A_, B_ = C[ja % n], C[jb % n]; tA = unit(C[ja % n] - C[(ja - tg) % n]); tB = unit(C[(jb + tg) % n] - C[jb % n])
            old = C[np.arange(ja, jb + 1) % n]; Lo = clen(old)[-1]; net = float(np.degrees(np.arccos(np.clip(tA @ tB, -1, 1))))
            pre = C[np.arange(ja - ctx, ja) % n]; post = C[np.arange(jb + 1, jb + 1 + ctx) % n]
            for rho in RH:
                D = dubins(A_, tA, B_, tB, rho)
                if D is None: continue
                new, tt = D; Ln = clen(new)[-1]
                if Ln > 1.6 * Lo + 1.0 * SP or tt > net + 150: continue
                mt = turn_open(np.vstack([pre, new, post])); cands.append((mt, l1 + l2, l1, l2, rho, old, fine(new))); break   # the largest circle for this piece
    cands = [c for c in cands if c[0] < t0 - 5]
    cands.sort(key=lambda c: (max(c[0], GOAL) // 4, c[1], c[0])); why = {}; tried = 0
    for mt, _, l1, l2, rho, old, new in cands:
        if tried >= NTRY: break
        tried += 1; res = {}; fail = None
        for m2, (Pm, zm) in enumerate(pics):
            if single is not None and m2 != single: continue
            Pn = splice(Pm, old, new)
            if Pn is None or (isinstance(Pn, str) and Pn == 'part'): continue
            if isinstance(Pn, str): fail = '%s %s' % (name(m2), Pn); break
            if FREEZE and m2 == r_ and base is not None: fail = 'the first picture must stay'; break
            try: zn = W.height(Pn, (Pm, zm))
            except Exception: zn = None
            if zn is None or len(zn) != len(Pn) or TG.dg(Pn, zn)[1] != codes[m2]: fail = 'another diagram'; break
            Cn = closed(Pn); jn = cKDTree(Cn).query(new[[0, len(new) // 2, -1]])[1]; tn = turn_closed(Cn); w_ = int((clen(new)[-1] / SP + 1.5) / H / 2) + 1; loc = tn[np.arange(jn[1] - w_, jn[1] + w_ + 1) % len(Cn)].max()
            if loc > mt + 8: fail = 'the new piece does not fit the picture (turn %.0f)' % loc; break
            q0, q1 = qual((Pm, zm)), qual((Pn, zn))
            if (q1 < np.minimum(q0, FLOOR) - 1e-6).any(): fail = 'less room'; break
            a0, a1 = GD.angle((Pm, zm)), GD.angle((Pn, zn))
            if a1 < min(a0, AMIN) - 1e-6: fail = 'a flat crossing'; break
            res[m2] = (Pn, zn)
        if fail is None and mm not in res: fail = 'the picture itself does not get the piece'
        if fail is None and base is not None: fail = pairs_ok(res, base)
        if fail:
            why[fail.split(':')[-1].strip()[:44]] = why.get(fail.split(':')[-1].strip()[:44], 0) + 1
            if VERB: print('       %.1f + %.1f SP, radius %.1f, turn %.0f: %s' % (l1, l2, rho, mt, fail))
            continue
        return res, 'turn %.0f -> %.0f degrees (%.1f + %.1f SP replaced, circle of %.1f SP; %s)' % (t0, mt, l1, l2, rho, ' '.join(name(x) for x in sorted(res, reverse=True)))
    return None, 'turn %.0f degrees: stays (%d courses; %s)' % (t0, len(cands), ', '.join('%s: %d' % kv for kv in why.items()) or 'none is rounder')
codes = [TG.dg(*p)[1] for p in pics]; base = {i: (pair(pics[i + 1], pics[i]), pair(pics[i], pics[i + 1])) for i in range(r_)}
assert all(b[0] is not None and b[1] is not None for b in base.values()), 'no arc between two pictures'
before = {mm: [t for _, t in corners(pics[mm][0])[1]] for mm in range(len(pics))}; failed = []; log = []
key = lambda p: tuple(np.round(p / (0.6 * SP)).astype(int))
for rnd in range(80):
    todo = []
    for mm in range(len(pics)):
        C, cs = corners(pics[mm][0])
        for j, t in cs:
            if not any(np.linalg.norm(C[j] - p) < 0.6 * SP and m_ == mm for m_, p in failed): todo.append((t, mm, j, C))
    if not todo: break
    t, mm, j, C = max(todo, key=lambda x: x[0]); res, txt = attempt(mm, C, j, t, base)
    print('%s at (%.1f, %.1f) SP: %s' % (name(mm), C[j][0] / SP, C[j][1] / SP, txt), flush=True); log.append((r_ - mm, tuple(C[j] / SP), t, txt))
    if res is None: failed.append((mm, C[j].copy())); continue
    for m2, pz in res.items(): pics[m2] = pz
    for m2 in range(len(pics)):                                       # (a picture that did not get the piece may still have this corner: it is tried again there)
        failed[:] = [(a, p) for a, p in failed if not (a == m2 and m2 in res and np.linalg.norm(p - C[j]) < 6 * SP)]
assert all(TG.dg(*p)[1] == c for p, c in zip(pics, codes))
after = {mm: [t for _, t in corners(pics[mm][0])[1]] for mm in range(len(pics))}; out = dict(u, pics=[(P * g, z) for P, z in pics], round_log=log)
for i in range(r_ - 1, -1, -1):
    q, b0 = pair(pics[i + 1], pics[i]), base[i][0]; q2, b2 = pair(pics[i], pics[i + 1]), base[i][1]
    print('arc %d: lifted %.1f -> %.1f SP, laid %.1f -> %.1f SP; from its ends to the next crossing of the rest: %.1f / %.1f -> %.1f / %.1f SP' % (r_ - i, b0['L'], q['L'], b2['L'], q2['L'], *b0['gaps'], *q['gaps']))
if u.get('pics_before'):                                            # the tidy picture before the 4-move (a picture of its own)
    Xe, ze = u['pics_before'][0]; keep = (pics, codes, r_); pics = [(np.asarray(Xe, float) / g, np.asarray(ze, float))]; codes = [TG.dg(*pics[0])[1]]; r_ = 0; failed = []; b_ = [t for _, t in corners(pics[0][0])[1]]
    for rnd in range(30):
        C, cs = corners(pics[0][0]); cs = [(j, t) for j, t in cs if not any(np.linalg.norm(C[j] - p) < 0.6 * SP for _, p in failed)]
        if not cs: break
        j, t = cs[0]; res, txt = attempt(0, C, j, t, None); print('tidy picture at (%.1f, %.1f) SP: %s' % (C[j][0] / SP, C[j][1] / SP, txt), flush=True)
        if res is None: failed.append((0, C[j].copy())); continue
        pics[0] = res[0]
    a_ = [t for _, t in corners(pics[0][0])[1]]; out['pics_before'] = [(pics[0][0] * g, pics[0][1])] + list(u['pics_before'][1:]); print('tidy picture: corners over %.0f degrees: %d -> %d (sharpest %.0f -> %.0f)' % (TH, len(b_), len(a_), max(b_, default=0), max(a_, default=0)))
    pics, codes, r_ = keep
pickle.dump(out, open(OUT, 'wb'), protocol=5); nb = sum(len(v) for v in before.values()); na = sum(len(v) for v in after.values())
print('corners over %.0f degrees in the pictures: %d -> %d; sharpest %.0f -> %.0f degrees; written %s' % (TH, nb, na, max((max(v, default=0) for v in before.values()), default=0), max((max(v, default=0) for v in after.values()), default=0), OUT))
