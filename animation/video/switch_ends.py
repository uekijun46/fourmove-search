"""switch_ends.py UNI OUT: the ends of the arcs are laid like a switch of a railway.

In the pictures of UNI (union.py: X_r, ..., X_0) two consecutive pictures differ in one arc.  At an end of this arc the arc before
the move and the arc after the move leave the rest of the curve in two directions, often with a corner, and sometimes right next to a
crossing of the rest, so that the arc seems to turn about this crossing.  Here both arcs are laid again near this end: they go on
together in the direction of the rest for a piece (so the fixed piece between the crossing and the place where the two arcs part gets
longer), and then each of them turns evenly into its old course.  If one of the two arcs leaves the rest without a corner, it stays
and the other one follows it for a piece.  Every picture that runs along a piece that is laid again gets the new piece, so the
pictures still differ only in the arcs.  A new course is taken only if every picture keeps its diagram and its room.
(The pictures are sampled independently of each other, so everything is done with the curves, not with their points.)"""
import sys, os, pickle, numpy as np
UNI, OUT = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0], 'rev_tmp']; os.makedirs('rev_tmp', exist_ok=True)
import anim_local as L
from anim_local import SP
from anim_tight import quality
import guided as GD
AMIN = float(os.environ.get('SWAMIN', '40'))
import bclib as B, tight as TG, straight as W
from geom import extract, cumlen
from scipy.spatial import cKDTree
env = lambda k, d: float(os.environ.get(k, d))
u = pickle.load(open(UNI, 'rb')); g = u['g']; pics = [(np.asarray(P, float) / g, np.asarray(z, float)) for P, z in u['pics']]; codes = [TG.dg(*p)[1] for p in pics]
GAP, TOK, TKEEP = env('SWGAP', '1.8'), env('SWTURN', '30'), env('SWKEEP', '22')   # wanted fixed piece (SP); turn that is left alone; turn up to which an arc serves as the common piece
FLOOR = np.array([env('RDSS', '1.3'), env('RDCC', '2.0'), env('RDX', '1.3')]); NTRY = int(env('SWTRY', '90')); FREEZE = bool(os.environ.get('SWFREEZE'))   # (part 3: the first picture is reached by the tightening, it stays); TOL = 0.05 * SP
TOL = 0.05 * SP
def qual(p):
    d = quality(p[0] * g, p[1], SP * g); return np.array([d['dss'], d['dcc'], d['dx']])
unit = lambda v: v / max(1e-12, np.linalg.norm(v))
ang = lambda a, b: float(np.degrees(np.arccos(np.clip(unit(a) @ unit(b), -1, 1))))
clen = lambda Q: np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]
def pt(Q, S, x): return np.stack([np.interp(x, S, Q[:, 0]), np.interp(x, S, Q[:, 1])], -1)
def fine(Q, h=0.03):
    S = clen(Q); m = max(2, int(S[-1] / (h * SP)) + 1); return pt(Q, S, np.linspace(0, S[-1], m))
def closed(P): return fine(np.vstack([P, P[:1]]))                 # the closed curve, points 0.03 SP apart
def maxturn(Q, w=1.0):
    """the largest turn of the open polyline Q: between the chords of w SP before and after a point"""
    S = clen(Q); x = np.arange(w * SP, S[-1] - w * SP, 0.1 * SP)
    if len(x) == 0: return 0.0
    a, b, c = pt(Q, S, x - w * SP), pt(Q, S, x), pt(Q, S, x + w * SP); v1, v2 = b - a, c - b
    return float(np.degrees(np.arccos(np.clip((v1 * v2).sum(1) / np.maximum(1e-12, np.linalg.norm(v1, axis=1) * np.linalg.norm(v2, axis=1)), -1, 1))).max())
def walk(C, j, s, w):
    """the open polyline along the closed fine curve C from point j in direction s, w SP long"""
    m = int(w / 0.03) + 1; return C[(j + s * np.arange(m)) % len(C)]
def arc_ends(Pb, Pa, Cb, Ca):
    """the arc of the picture Pb that is not in Pa (found as the generator finds it: the curve is followed, so a crossing with another
    strand does not count as lying on it): indices on the fine curve Cb of its two ends (the points at which the two curves part), length (SP)"""
    par, _ = B.locate(Pa, Pb, 0.12 * SP, True, 4); on = ~np.isnan(par); n = len(Pb)
    if on.all() or not on.any(): return None
    s0 = int(np.argmax(on)); idx = (s0 + np.arange(n)) % n; f = on[idx]; runs = []; i = 0
    while i < n:
        if f[i]: i += 1; continue
        j = i
        while j < n and not f[j]: j += 1
        runs.append((i, j)); i = j
    i0, j0 = max(runs, key=lambda t: t[1] - t[0]); ia, ib = idx[i0 - 1], idx[j0 % n]; tr = cKDTree(Ca); out = []
    for k, s in ((ia, 1), (ib, -1)):                               # from the last point on Pa into the arc, as long as the curves stay together
        j = int(cKDTree(Cb).query(Pb[k])[1]); m = 0
        while m < 40 and tr.query(Cb[(j + s * (m + 1)) % len(Cb)])[0] < 0.04 * SP: m += 1
        out.append((j + s * m) % len(Cb))
    return out[0], out[1], ((out[1] - out[0]) % len(Cb)) * 0.03
def dubins(p0, t0, p1, t1, rho, step=0.03):
    """the shortest course from p0 (direction t0) to p1 (direction t1) that nowhere turns more tightly than a circle of radius rho (SP):
    arcs of this circle and straight pieces.  None if it winds too much"""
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
        if best is None or tot < best[0]: best = (tot, np.array(pts))
    return None if best is None else best[1]
def lay(Q, lead, R, c):
    """the course Q (from the end point on, fine) laid again: along lead (it starts at Q[0]), then into Q, which is reached R SP after
    the length of lead, with turns of radius at least c SP.  Returns (old piece, new piece), both from Q[0] to the same point of Q"""
    S = clen(Q); w1 = clen(lead)[-1] + R * SP
    if w1 > S[-1] - 0.5 * SP: return None
    p1 = pt(Q, S, w1); t1 = pt(Q, S, w1 + 0.3 * SP) - pt(Q, S, w1 - 0.3 * SP); D = dubins(lead[-1], lead[-1] - lead[-2], p1, t1, c)
    if D is None or clen(D)[-1] > max(2.0 * R, R + 3.0) * SP: return None
    return Q[S <= w1 + 1e-12], fine(np.vstack([lead, D[1:]]))
def splice(Pm, old, new):
    """the picture Pm with the piece old replaced by new, if Pm runs along old.  Returns None if Pm does not have this piece (or leaves it
    before new leaves it), a text if Pm has only a part of it, else the new points"""
    So = clen(old); Lo = So[-1]; d, k = cKDTree(old).query(Pm); n = len(Pm); h = np.median(np.linalg.norm(np.diff(Pm, axis=0), axis=1))
    inq = (d < TOL) & (So[k] > 0.02 * SP) & (So[k] < Lo - 0.02 * SP)
    if not inq.any(): return None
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
    if lo > 2.0 * h + 0.1 * SP or hi < Lo - 2.0 * h - 0.1 * SP: return 'has only a part of the piece (%.1f to %.1f of %.1f SP)' % (lo / SP, hi / SP, Lo / SP)
    fwd = par[-1] > par[0]; Sn = clen(new); m = max(1, int(round(Sn[-1] / h))); ins = pt(new, Sn, np.linspace(0, Sn[-1], m + 1))
    if not fwd: ins = ins[::-1]
    a, b = (order[0] - 1) % n, (order[-1] + 1) % n                 # the neighbours that stay
    if np.linalg.norm(ins[0] - Pm[a]) < 0.5 * h: ins = ins[1:]
    if len(ins) and np.linalg.norm(ins[-1] - Pm[b]) < 0.5 * h: ins = ins[:-1]
    keep = [(b + i) % n for i in range((a - b) % n + 1)]          # from b round to a
    out = np.vstack([Pm[keep], ins])
    return np.roll(out, -keep.index(0), axis=0) if 0 in keep else out      # (the curve starts at the same point as before)
def trim(old, new):
    """the two pieces without their common beginning and end (0.15 SP of it are kept)"""
    dn = cKDTree(old).query(new)[0]; fd = np.where(dn > 0.02 * SP)[0]
    if len(fd) == 0: return None
    i0, i1 = max(0, fd[0] - 5), min(len(new) - 1, fd[-1] + 5); tr = cKDTree(old); k0, k1 = int(tr.query(new[i0])[1]), int(tr.query(new[i1])[1])
    if k1 - k0 < 4: return None
    return np.vstack([new[i0], old[k0 + 1:k1], new[i1]]), new[i0:i1 + 1]
def apply(old, new):
    out = {}; tn = trim(old, new)
    if tn is None: return out
    old, new = tn
    for mm, (Pm, zm) in enumerate(pics):
        Pn = splice(Pm, old, new)
        if Pn is None: continue
        if FREEZE and mm == len(pics) - 1: return 'the first picture must stay'
        if isinstance(Pn, str): return 'X%d %s' % (len(pics) - 1 - mm, Pn)
        try: zn = W.height(Pn, (Pm, zm))
        except Exception: zn = None
        if zn is None or len(zn) != len(Pn) or TG.dg(Pn, zn)[1] != codes[mm]: return 'X%d would be another diagram' % (len(pics) - 1 - mm)
        q0, q1 = qual((Pm, zm)), qual((Pn, zn))
        if (q1 < np.minimum(q0, FLOOR) - 1e-6).any(): return 'X%d would lose room (%s -> %s)' % (len(pics) - 1 - mm, np.round(q0, 2), np.round(q1, 2))
        a0, a1 = GD.angle((Pm, zm)), GD.angle((Pn, zn))                # two strands must not cross at a flat angle (the strand below is then hidden over a long piece)
        if a1 < min(a0, AMIN) - 1e-6: return 'X%d would get a flat crossing (%.0f -> %.0f degrees)' % (len(pics) - 1 - mm, a0, a1)
        out[mm] = (Pn, zn)
    return out
def first_pass(P, z, p, v):
    """arclength (SP) from the point p of the curve to the next crossing in the direction v"""
    S, _ = cumlen(P); tot = S[-1]; C = np.vstack([P, P[:1]]); j = int(cKDTree(P).query(p)[1]); s = 1 if (C[j + 1] - P[j]) @ v > 0 else -1
    x = ((np.array([q[0] for q in extract(P, z)['passes']]) - S[j]) * s) % tot / SP; x = x[x > 0.15]; return float(x.min())
rows = []
RR = (6.0, 5.0, 4.0, 3.2, 2.5, 2.0, 1.5, 1.1); CC = (2.6, 2.1, 1.7, 1.4, 1.15, 0.9)
for i in range(len(pics) - 2, -1, -1):                              # the arc moves in their order: from pics[i+1] to pics[i]
    name = 'arc %d' % (len(pics) - 1 - i)
    for end in (0, 1):
        (Pb, zb), (Pa, za) = pics[i + 1], pics[i]; Cb, Ca = closed(Pb), closed(Pa); e = arc_ends(Pb, Pa, Cb, Ca); ea = arc_ends(Pa, Pb, Ca, Cb); tag = '%s end %d' % (name, end + 1)
        if e is None or ea is None: print('%s: no arc found' % name); break
        jb, sb = ((e[0], 1), (e[1], -1))[end]; p = Cb[jb]; Lb, La = e[2], ea[2]
        ja, sa = min(((ea[0], 1), (ea[1], -1)), key=lambda x: np.linalg.norm(Ca[x[0]] - p))
        if np.linalg.norm(Ca[ja] - p) > 0.8 * SP: print('%s: the ends of the two arcs are %.1f SP apart: left' % (tag, np.linalg.norm(Ca[ja] - p) / SP)); continue
        restf = walk(Cb, jb, -sb, 6.0)                              # the rest, from p backwards
        gap = first_pass(Pb, zb, p, restf[1] - p); inb = first_pass(Pb, zb, p, Cb[(jb + 20 * sb) % len(Cb)] - p); ina = first_pass(Pa, za, p, Ca[(ja + 20 * sa) % len(Ca)] - p)
        def courses(f):
            """the two courses from the point of the rest f SP before p"""
            m = int(round(f / 0.03)); r_ = restf[:m + 1][::-1]; return np.vstack([r_, walk(Cb, jb, sb, min(16.0, 0.6 * Lb))[1:]]), np.vstack([r_, walk(Ca, ja, sa, min(16.0, 0.6 * La))[1:]])
        Qb2, Qa2 = courses(1.5); mt = maxturn; tb0, ta0 = maxturn(Qb2[:int(4.0 / 0.03)]), maxturn(Qa2[:int(4.0 / 0.03)]); need = max(0.0, GAP - gap)       # the turn within 2.5 SP of the end; need = max(0.0, GAP - gap)
        if need <= 0 and max(tb0, ta0) <= TOK: print('%s: fixed piece %.2f SP, turns %.0f / %.0f degrees: left' % (tag, gap, tb0, ta0)); rows.append((tag, gap, gap, tb0, ta0, tb0, ta0)); continue
        cands = []; limb, lima = 0.45 * Lb, 0.45 * La                  # (the new course may pass a crossing of the old one; the diagram is checked)
        def add(kind, f, ext, lead, Qb, Qa, dob, doa):
            for Rb in (RR if dob else (0,)):
                for Ra in (RR if doa else (0,)):
                    for c in CC:
                        if (dob and ext + Rb > limb + f) or (doa and ext + Ra > lima + f) or (f >= 0.5 and ((dob and Rb < f + 0.8) or (doa and Ra < f + 0.8))): continue
                        lb = lay(Qb, lead, Rb, c) if dob else None; la = lay(Qa, lead, Ra, c) if doa else None
                        if (dob and lb is None) or (doa and la is None): continue
                        pre = restf[:int(1.5 / 0.03)][::-1] if f < 1.0 else np.zeros((0, 2))
                        k1 = int(1.0 / 0.03); tb1 = mt(np.vstack([pre, lb[1], Qb[len(lb[0]):len(lb[0]) + k1]])) if lb else tb0; ta1 = mt(np.vstack([pre, la[1], Qa[len(la[0]):len(la[0]) + k1]])) if la else ta0
                        g1 = gap - (f if f >= 0.5 else 0.0) + ext
                        cands.append((max(tb1, ta1) + 0.3 * (tb1 + ta1) - 5.0 * min(g1, 2.5) + 3.0 * ((dob and ext + Rb - f > inb - 0.6) + (doa and ext + Ra - f > ina - 0.6)), kind, g1, Rb, Ra, c, lb, la, tb1, ta1))
        Qb0, Qa0 = courses(0.09); Sb, Sa = clen(Qb0), clen(Qa0); tdir = unit(Qb0[3] - Qb0[0])
        for ext in sorted({max(need, x) for x in (1.5, 1.2, 0.9, 0.6)}, reverse=True):   # the two arcs go on together
            if tb0 <= TKEEP: add('together along the arc before', 0.09, ext, Qb0[Sb <= (0.09 + ext) * SP], Qb0, Qa0, False, True)
            if ta0 <= TKEEP: add('together along the arc after', 0.09, ext, Qa0[Sa <= (0.09 + ext) * SP], Qb0, Qa0, True, False)
            add('together straight on', 0.09, ext, np.vstack([Qb0[:4], Qb0[3] + np.linspace(0.1, ext, 12)[:, None] * SP * tdir]), Qb0, Qa0, True, True)
        if need <= 0:                                               # the arcs leave the rest earlier (the fixed piece stays long enough)
            for f in (0.8, 1.6, 2.4, 3.2):
                if gap - f < GAP: break
                Qbf, Qaf = courses(f)
                add('the arcs leave the rest %.1f SP earlier' % f, f, 0.0, Qbf[:4], Qbf, Qaf, tb0 > TKEEP, ta0 > TKEEP)
            add('the arcs part at the same place', 0.09, 0.0, Qb0[:4], Qb0, Qa0, tb0 > TKEEP, ta0 > TKEEP)
        cands.sort(key=lambda x: x[0]); best = None; why = {}; seen = 0
        cands = [x for x in cands if not (need <= 0.2 and max(x[8], x[9]) > max(tb0, ta0) - 5) and not (need > 0.2 and max(x[8], x[9]) > max(tb0, ta0, 38) + 3)]
        for cnd in cands[::max(1, len(cands) // NTRY)]:
            score, kind, g1, Rb, Ra, c, lb, la, tb1, ta1 = cnd; res = {}; fail = None
            if need <= 0.2 and max(tb1, ta1) > max(tb0, ta0) - 5: continue
            if need > 0.2 and max(tb1, ta1) > max(tb0, ta0, 38) + 3: continue      # (a longer fixed piece is not worth a sharper turn)
            if seen > NTRY: break
            for l_ in (lb, la):
                if l_ is None: continue
                r_ = apply(*l_)
                if isinstance(r_, str): seen += 'part of the piece' not in r_ and 'more than once' not in r_; fail = r_; break
                if set(r_) & set(res): fail = 'a picture has both arcs'; break
                res.update(r_)
            if fail:
                if fail.split(' (')[0] not in why and os.environ.get('SWVERB'): print('      ', kind, Rb, Ra, c, '%.0f/%.0f' % (tb1, ta1), fail)
                why[fail.split(' (')[0]] = why.get(fail.split(' (')[0], 0) + 1; continue
            if not res: why['no picture has the piece'] = why.get('no picture has the piece', 0) + 1; continue
            best = cnd + (res,); break
        if best is None:
            print('%s: fixed piece %.2f SP, turns %.0f / %.0f degrees: no better course (%d courses; %s)' % (tag, gap, tb0, ta0, len(cands), ', '.join('%s: %d' % kv for kv in why.items()) or 'no gain')); rows.append((tag, gap, gap, tb0, ta0, tb0, ta0)); continue
        score, kind, g1, Rb, Ra, c, lb, la, tb1, ta1, res = best
        for mm, pz in res.items(): pics[mm] = pz
        print('%s: fixed piece %.2f -> %.2f SP, turns %.0f / %.0f -> %.0f / %.0f degrees (%s; old courses after %.1f / %.1f SP, radius %.2f SP; pictures %s)' % (tag, gap, g1, tb0, ta0, tb1, ta1, kind, Rb, Ra, c, ' '.join('X%d' % (len(pics) - 1 - mm) for mm in sorted(res, reverse=True))))
        rows.append((tag, gap, g1, tb0, ta0, tb1, ta1))
assert all(TG.dg(*p)[1] == c for p, c in zip(pics, codes))
done = sum(abs(r[2] - r[1]) > 1e-9 or max(r[5:7]) < max(r[3:5]) - 1e-9 for r in rows)
pickle.dump(dict(u, pics=[(P * g, z) for P, z in pics], rounded=done, switch=rows), open(OUT, 'wb'), protocol=5)
print('laid again at %d of %d ends; fixed piece under 1.3 SP: %d -> %d; turn over 50 degrees: %d -> %d, over 35: %d -> %d; written %s' % (done, len(rows), sum(r[1] < 1.3 for r in rows), sum(r[2] < 1.3 for r in rows), sum(max(r[3:5]) > 50 for r in rows), sum(max(r[5:7]) > 50 for r in rows), sum(max(r[3:5]) > 35 for r in rows), sum(max(r[5:7]) > 35 for r in rows), OUT))
