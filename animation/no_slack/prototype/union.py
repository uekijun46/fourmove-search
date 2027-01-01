"""union.py REV OUT: room for all arcs at once.

REV (of reverse_arcs.py) holds the pictures X_r, X_{r-1}, ..., X_0 (k arcs undone): they differ only in the arcs, and each arc was laid
against the strands that were there.  Here each picture in turn is spread (strands that are too close push each other apart, hardly
any tension); the motion is extended to the plane and all the other pictures are carried along, so they still differ only in the arcs,
and an arc stays on its side of every other arc, also of those that are not in the picture.  This is repeated until every picture
has room.  OUT: the pictures (same coordinates as in REV)."""
import sys, os, pickle, time, numpy as np
REV, OUT = sys.argv[1], sys.argv[2]
sys.argv = [sys.argv[0], '/tmp/tight/rev_tmp']
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
import anim_local as L
from anim_local import T, A, M, G, SP
from anim_tight import quality
import bclib as B, tight as TG, straight as W
from scipy.spatial import cKDTree
env = lambda k, d: float(os.environ.get(k, d))
if os.environ.get('UEPS'): B.EPS[0] = float(os.environ['UEPS']) * SP
rv = pickle.load(open(REV, 'rb')); g = rv['g']; pics = [(P / g, z) for P, z in rv['pics']]; codes = [TG.dg(*p)[1] for p in pics]
REPU, LAMU, STEPSU, DSS, DCC, SWEEPS = env('UREP', '2.7'), env('ULAM', '0.03'), int(env('USTEPS', '160')), env('UDSS', '2.0'), env('UDCC', '2.3'), int(env('USWEEPS', '4'))
def qual(p):
    d = quality(p[0] * g, p[1], SP * g); return d['dss'], d['dcc'], d['dx'], d['score']
leng = lambda p: TG.even(p[0], 0.25 * SP)[2] / SP
show = lambda tag: print(tag + ' lengths ' + ' '.join('%.0f' % leng(p) for p in pics) + ' SP;' + ''.join('   X%d: strands %.1f, crossings %.1f, crossing-strand %.1f SP, score %.2f;' % ((len(pics) - 1 - k,) + qual(p)) for k, p in enumerate(pics)), flush=True)
show('at the start:')
import guided as GD
GREP, GX = env('UGREP', '1.8'), env('UGX', '1.5')
def ghosts(k):
    """the arcs of the other pictures that are not in picture k (each once), as points half a SP apart, without the pieces next to their
    ends and next to the places where they cross picture k: these push the strands of picture k away while it is tightened"""
    Pk = pics[k][0]; Dk = B.dense(Pk, 12); tk = cKDTree(Dk); kept = []; out = []
    A1 = np.vstack([Pk, Pk[:1]]); a0, a1 = A1[:-1], A1[1:]
    for j in range(len(pics)):
        if j == k: continue
        Pj = pics[j][0]; off = tk.query(Pj)[0] > 0.15 * SP; n = len(Pj)
        if not off.any() or off.all(): continue
        s0 = int(np.argmin(off)); idx = (s0 + np.arange(n)) % n; f = off[idx]; i = 0
        while i < n:
            if not f[i]: i += 1; continue
            e = i
            while e < n and f[e]: e += 1
            g = Pj[idx[max(0, i - 1):min(n, e + 1)]]; i = e
            if len(g) < 4: continue
            L = np.r_[0, np.cumsum(np.linalg.norm(np.diff(g, axis=0), axis=1))]
            if L[-1] < 2 * GX * SP: continue
            m = max(4, int(L[-1] / (0.5 * SP))); u = np.linspace(0, L[-1], m); q = np.stack([np.interp(u, L, g[:, c]) for c in (0, 1)], 1)
            if kept and (cKDTree(np.vstack(kept)).query(q)[0] < 0.3 * SP).mean() > 0.8: continue       # the same arc, seen in another picture
            kept.append(q)
            # where the arc crosses picture k
            b0, b1 = g[:-1], g[1:]; d1 = (a1 - a0)[None]; d2 = (b1 - b0)[:, None]; w = (a0[None] - b0[:, None]); den = d1[..., 0] * d2[..., 1] - d1[..., 1] * d2[..., 0]
            with np.errstate(divide='ignore', invalid='ignore'):
                ta = (w[..., 1] * d2[..., 0] - w[..., 0] * d2[..., 1]) / den; tb = (w[..., 1] * d1[..., 0] - w[..., 0] * d1[..., 1]) / den
            hit = (np.abs(den) > 1e-14) & (ta >= 0) & (ta <= 1) & (tb >= 0) & (tb <= 1); gi, ai = np.nonzero(hit); xs = L[gi] + tb[gi, ai] * (L[gi + 1] - L[gi])
            free = (u > GX * SP) & (u < L[-1] - GX * SP)
            for x in xs: free &= np.abs(u - x) > GX * SP
            out.append(q[free])
    return np.vstack(out) if out else np.zeros((0, 2))
_forces = TG.forces
def with_ghosts(Gp):
    tg = cKDTree(Gp) if len(Gp) else None
    def f(T, s, tot, ex, sp, rep, *a, **kw):
        F, G_ = _forces(T, s, tot, ex, sp, rep, *a, **kw)
        if tg is not None:
            for i, nb in enumerate(tg.query_ball_point(T, GREP * sp)):
                if nb:
                    dv = T[i] - Gp[nb]; d = np.linalg.norm(dv, axis=1) + 1e-12; F[i] += (np.where(d > 0.05 * sp, (GREP * sp - d) / d, 0.0)[:, None] * dv).sum(0)
        return F, G_
    return f
def ustep(k, phases=None, guard=False, filt=None, ghost=False):
    P_, z_ = pics[k]; t0 = time.time()
    if filt is not None:                                            # a filter along the curve in place of a tightening
        sm, a_ = GD.smooth((P_, z_), codes[k], filt)
        if a_ <= 0: return 'no smoothing possible'
        o = [GD.even_z(P_, z_, 0.25 * SP), sm]; Ls = [TG.even(x[0], 0.25 * SP)[2] for x in o]
    else:
        if ghost: TG.forces = with_ghosts(ghosts(k))
        try: o, Ls = TG.tighten(P_, z_, rep=REPU, phases=phases or ((LAMU, 0.13, STEPSU),))
        except AssertionError as e_: return 'tightening: ' + repr(e_)
        finally: TG.forces = _forces
    pieces = W.way(o, codes[k])
    if None in pieces or not pieces: return 'no straight pieces'
    new = list(pics); new[k] = o[-1]
    for j in range(len(pics)):
        if j == k: continue
        fr = [dict(P=pics[j][0].copy(), z=pics[j][1])]
        for A_, B_, za in pieces:
            m = max(2, int(np.ceil(np.linalg.norm(B_ - A_, axis=1).max() / (0.3 * SP))) + 1)
            fr = B.carry_frames(fr, [A_ + t * (B_ - A_) for t in np.linspace(0, 1, m)], tol=0.2 * SP, plain=True, short=4)
            for r in fr: r.pop('_off', None); r.pop('_ghost', None)
        Pj = np.asarray(fr[0]['P'], float)
        if TG.dg(Pj, pics[j][1])[1] != codes[j]: return 'picture X%d would be another diagram' % (len(pics) - 1 - j)
        new[j] = (Pj, pics[j][1])
    way = max(np.linalg.norm(B_ - A_, axis=1).max() for A_, B_, za in pieces) / SP
    if guard:                                                       # (a smoothing step: no picture may lose its room)
        for j, p in enumerate(new):
            q_ = qual(p)
            f_ = env('UFLOOR', '1.3'); q0_ = qual(pics[j])
            if q_[0] < min(f_, q0_[0]) - 1e-6 or q_[1] < min(DCC, q0_[1]) - 1e-6 or q_[2] < min(f_, q0_[2]) - 1e-6: return 'refused: picture X%d would lose its room' % (len(pics) - 1 - j)
    pics[:] = new; return 'spread: %d states, %d pieces, length %.0f -> %.0f SP, largest step %.1f SP, %.0f s' % (len(o), len(pieces), Ls[0] / SP, Ls[-1] / SP, way, time.time() - t0)
if env('UTIDY', '0'):
    # ---- all pictures tidied together: the usual tightening (tension and repulsion) in very small doses, every picture in turn, the others
    #      carried along.  This goes down the sum of the tidiness of all pictures, so the result is tidy for each of them as far as the
    #      others allow, and it is round and even like a picture after an ordinary tidying
    turning = lambda p: GD.rough(GD.even_z(p[0], p[1], 0.25 * SP)[0])
    hist = [pics[-1]]; best = None; ph = ((env('ULAM', '1.3'), env('UFR', '0.13'), int(env('USTEPS', '8'))),)
    for s in range(SWEEPS):
        order = list(range(len(pics))) if s % 2 == 0 else list(range(len(pics) - 1, -1, -1))
        if env('UTIDY', '0') >= 3: order = [len(pics) - 1]            # only the picture with all arcs at their old places is tightened; the arcs at their new places push its strands away and are carried along
        msgs = [ustep(k, ph, ghost=env('UTIDY', '0') >= 2) for k in order]; hist.append(pics[-1])
        q = [qual(p) for p in pics]; w_ = min(min(x[0] / DSS, x[1] / DCC, x[2] / DSS) for x in q); L_ = [leng(p) for p in pics]; tu = [turning(p) for p in pics]
        print('sweep %d: %d of %d steps taken; lengths %s; strands at least %s SP; crossings %s; turning %s' % (s + 1, sum(m.startswith('spread') for m in msgs), len(msgs), ' '.join('%.0f' % x for x in L_), ' '.join('%.1f' % x[0] for x in q), ' '.join('%.1f' % x[1] for x in q), ' '.join('%.0f' % x for x in tu)), flush=True)
        for m in msgs:
            if not m.startswith('spread'): print('      ' + m)
        if w_ >= 1 and (best is None or sum(L_) < best[0]): best = (sum(L_), s + 1, list(pics), len(hist))
    if best is not None: pics[:] = best[2]; hist = hist[:best[3]]; print('taken: after sweep %d' % best[1])
    show('at the end:')
    d = [cKDTree(B.dense(pics[0][0], 12)).query(p[0])[0] / SP for p in pics]; print('points of each picture on the picture X%d (within 0.1 SP): ' % (len(pics) - 1) + ' '.join('%.0f %%' % (100 * (x < 0.1).mean()) for x in d))
    pickle.dump(dict(rv, pics=[(P * g, z) for P, z in pics], pics_before=rv['pics'], hist0=[(P * g, z) for P, z in hist]), open(OUT, 'wb'), protocol=5); print('written', OUT); sys.exit()
hist = [pics[-1]]; best = None; worst = lambda: min(min(qual(p)[0] / DSS, qual(p)[1] / DCC, qual(p)[2] / DSS) for p in pics)
for s in range(SWEEPS):
    todo = [k for k, p in enumerate(pics) if qual(p)[0] < DSS or qual(p)[1] < DCC or qual(p)[2] < DSS]
    if not todo: break
    for k in sorted(todo, key=lambda k: qual(pics[k])[0]):
        msg = ustep(k); print('sweep %d, X%d: %s' % (s + 1, len(pics) - 1 - k, msg), flush=True)
        if msg.startswith('spread'): hist.append(pics[-1])
    show('after sweep %d:' % (s + 1))
    w_ = worst()
    if best is None or w_ > best[0]: best = (w_, s + 1, list(pics), len(hist))
if best is not None: hist = hist[:best[3]]
if best is not None: pics[:] = best[2]; show('taken: the pictures after sweep %d:' % best[1])
sharp = lambda p: (lambda T_: float(max((lambda c: [c[min(len(c) - 1, i + 4)] - c[i] for i in range(len(c) - 1)])(np.r_[0, np.cumsum(np.degrees(np.abs(np.arctan2(*(lambda t: (t[:-1, 0] * t[1:, 1] - t[:-1, 1] * t[1:, 0], (t[:-1] * t[1:]).sum(1)))(np.diff(np.vstack([T_, T_[:2]]), axis=0))))))]))))(TG.even(p[0], 0.25 * SP)[0])
print('sharpest turn within 1 SP (degrees): ' + ' '.join('%.0f' % sharp(p) for p in pics))
turning = lambda p: GD.rough(GD.even_z(p[0], p[1], 0.25 * SP)[0])
print('total turning (degrees): ' + ' '.join('%.0f' % turning(p) for p in pics))
for s in range(int(env('USMOOTH', '6'))):                           # the wiggles that the spreading leaves are taken out: a filter along the curve, every picture in turn
    n_ok = 0
    for k in range(len(pics)):
        msg = ustep(k, None, True, env('USIG', '6')); n_ok += msg.startswith('spread'); print('smoothing %d, X%d: %s' % (s + 1, len(pics) - 1 - k, msg), flush=True)
        if msg.startswith('spread'): hist.append(pics[-1])
    show('after smoothing %d:' % (s + 1)); print('total turning (degrees): ' + ' '.join('%.0f' % turning(p) for p in pics))
    todo = [k for k, p in enumerate(pics) if qual(p)[0] < DSS or qual(p)[1] < DCC or qual(p)[2] < DSS] if env('UROOM', '0') else []      # (room again where the smoothing has used it: this brings the wiggles back, so it is off)
    for k in todo:
        msg = ustep(k); print('   room again, X%d: %s' % (len(pics) - 1 - k, msg), flush=True)
        if msg.startswith('spread'): hist.append(pics[-1])
    if not n_ok and not todo: break
show('at the end:'); print('total turning (degrees): ' + ' '.join('%.0f' % turning(p) for p in pics))
# the pictures still differ only in the arcs?
d = [cKDTree(B.dense(pics[0][0], 12)).query(p[0])[0] / SP for p in pics]; print('points of each picture on the picture X%d (within 0.1 SP): ' % (len(pics) - 1) + ' '.join('%.0f %%' % (100 * (x < 0.1).mean()) for x in d))
pickle.dump(dict(rv, pics=[(P * g, z) for P, z in pics], pics_before=rv['pics'], hist0=[(P * g, z) for P, z in hist]), open(OUT, 'wb'), protocol=5); print('written', OUT)
