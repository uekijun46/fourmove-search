"""backcalc2.py SRC K OUT: the picture from which the arc moves before the 4-move K need no tidying between them.

SRC is a run with tidyings (raw parts).  In its part K the arc moves and the tidyings alternate.  Each tidying is a motion of the
curve; it is extended to a motion of the plane.  The picture before the 4-move K-1 (the end of the last tidying of part K-1) is
carried by all these motions, one after the other: the arcs that are moved later are still at their old places in it, but the
strands around them lie already where the tidyings bring them.  The old arcs come out with corners (the plane is squeezed where
slack is taken out); they are tightened and smoothed while the rest of the curve stays.

OUT (a pickle): states (natural scale: coordinates of the frames of that last tidying, divided by the factor) on the way to this
picture, and the picture itself; anim_local.py with BACK=OUT puts this adjustment into the last tidying of part K-1."""
import sys, os, pickle, numpy as np
sys.path.insert(0, '/home/claude/w16'); sys.path.insert(0, '/tmp/tight')
import bclib as B
import tight as TG
from scipy.spatial import cKDTree

SRC, K, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
env = lambda k, d: float(os.environ.get(k, d))
load = lambda k: pickle.load(open(f'{SRC}/part_{k:02d}.pkl', 'rb'))
kind, runs, tidy_curves, haus, code = B.kind, B.runs, B.tidy_curves, B.haus, B.code
SP = 0.02


def pdist(A, S):
    """largest distance from the points A to the closed polygon S"""
    return float(cKDTree(B.dense(S, 12)).query(A)[0].max())


def change(r0, r1, tag):
    """the change of the coordinates between two frames that show the same picture: P1 = a P0 + b (the camera goes with it)"""
    a = float(r0['s']) / float(r1['s']); b = np.asarray(r1['c'], float) - a * np.asarray(r0['c'], float)
    d = pdist(a * r0['P'].astype(float) + b, r1['P'].astype(float)); d0 = pdist(r0['P'].astype(float), r1['P'].astype(float))
    if d > 0.004:                                                   # the cameras do not say it: found from the curves
        sa, sb, e0, e1 = B.sim_fit(r0['P'].astype(float), r1['P'].astype(float)); assert e1 < 0.004, f'{tag}: the two frames do not show the same picture ({d:.4f}, {e1:.4f})'
        a, b, d = sa, sb, pdist(sa * r0['P'].astype(float) + sb, r1['P'].astype(float))
    print(f'{tag}: coordinates times {a:.4f} plus {np.round(b, 4)}; curves apart {d0:.4f} before, {d:.4f} after')
    return a, b


R = load(K); seg = runs(R); Rp = load(K - 1); sp = runs(Rp)
i4 = [i for i, s in enumerate(seg) if '4-move' in s[0]][0]; pre = seg[:i4]
arcs = [s for s in pre if s[0] != 'tidying']; tids = [s for s in pre if s[0] == 'tidying']; r_ = len(arcs)
assert len(arcs) == len(tids) and all(pre[2 * i] is arcs[i] and pre[2 * i + 1] is tids[i] for i in range(r_)), 'arc moves and tidyings do not alternate'
j4 = [i for i, s in enumerate(sp) if '4-move' in s[0]][-1]
assert j4 == len(sp) - 1 and sp[j4 - 1][0] == 'tidying', 'part K-1 does not end with a tidying and a 4-move that leaves the curve'
ta, tb = sp[j4 - 1][1], sp[j4 - 1][2]; _, mo = tidy_curves(Rp, ta, tb); q = Rp[mo[-1]]; f4 = sp[j4][1]
g = float(open(f'{SRC}/factor_{K:02d}.txt').read().replace('np.float64(', '').replace(')', ''))
print(f'part {K - 1}: last tidying frames {ta}-{tb}, 4-move from frame {f4}; part {K}: {r_} arc moves; factor {g:.4f}')
assert max(np.abs(np.asarray(Rp[t]['c'], float) - np.asarray(q['c'], float)).max() for t in range(mo[0], len(Rp))) < 1e-9 and len({float(Rp[t]['s']) for t in range(mo[0], len(Rp))}) == 1, 'the view moves in the last tidying or the 4-move of part K-1'

# ---- the picture before the 4-move K-1, carried by the tidyings of part K
a_, b_ = change(Rp[-1], R[0], f'part {K - 1} -> part {K}'); acc = (a_, b_)        # acc: from the coordinates of the last tidying of part K-1 to the present ones
cur = B.apply_sim(dict(q), a_, b_); cur['P'] = np.asarray(cur['P'], float); c0 = code(q); off = np.zeros(len(q['P']), bool); Z = []
assert code(cur) == c0
back = lambda P, acc: (np.asarray(P, float) - acc[1]) / acc[0]
for i, (_, a, b) in enumerate(tids):
    T_ = tidy_curves(R, a, b)[0]; done = None
    for opt in (dict(tol=0.004, plain=True, short=4), dict(tol=0.02), dict(tol=0.008, plain=True, short=4), dict(tol=0.002, plain=True, short=4)):
        c = B.carry_frames([dict(cur)], T_, **opt)[0]
        if TG.dg(c['P'], c['z'].astype(float))[1] == c0: done = c; break
        print(f'   tidying {i + 1} with {opt}: another diagram')
    assert done is not None, f'tidying {i + 1}: the carried picture is another diagram'
    off |= done.pop('_off'); done.pop('_ghost'); cur = done
    print(f'tidying {i + 1} of {r_}: {len(T_)} frames; carried with {opt}; points of old arcs so far {int(off.sum())} of {len(off)}; the rest against the end of the tidying: {pdist(cur["P"][~off], T_[-1]):.4f}')
    Z.append(back(cur['P'], acc))
    nxt = R[tids[i][2]]                                              # the first frame after the tidying
    a_, b_ = change(R[b - 1], nxt, f'   after tidying {i + 1}'); cur = B.apply_sim(cur, a_, b_); cur['P'] = np.asarray(cur['P'], float); acc = (a_ * acc[0], a_ * acc[1] + b_)
z = q['z'].astype(float); Q = q['P'].astype(float); Y0 = Z[-1]
print('carried picture: largest way of a point %.1f SP; old arcs %d points' % (np.linalg.norm(Y0 - Q, axis=1).max() / g / SP, off.sum()))

# ---- the old arcs are tightened and smoothed; the rest stays
gh = Y0[off] / g; tr = cKDTree(gh); r0, r1 = env('BR0', '1.0'), env('BR1', '3.0')
wf = lambda Tp: (lambda x: x * x * (3 - 2 * x))(np.clip((r1 - tr.query(Tp)[0] / SP) / (r1 - r0), 0, 1))
turn = lambda P_: (lambda t: np.degrees(np.abs(np.arctan2(t[:-1, 0] * t[1:, 1] - t[:-1, 1] * t[1:, 0], (t[:-1] * t[1:]).sum(1)))))(np.diff(np.vstack([P_, P_[:2]]), axis=0))
def sharp(P_):                                                       # the sharpest turn within 1 SP (natural scale)
    T_, u, L = TG.even(P_, 0.25 * SP); t = turn(T_); c = np.r_[0, np.cumsum(t)]; n = len(t); return float(max(c[min(n, i + 4)] - c[i] for i in range(n)))
def room(P_, z_):
    ex = TG.extract(P_, z_); return TG.close(P_, ex) / SP if ex['n'] > 1 else 9.0
out, Ls = TG.tighten(Y0 / g, z, rep=env('REP', '2.7'), phases=((0.44, 0.06, 96), (1.3, 0.13, int(env('BSTEPS', '480'))), (0.44, 0.05, 160)), wfun=wf)
print('old arcs tightened: %d states; length %.0f -> %.0f SP; sharpest turn within 1 SP %.0f -> %.0f degrees; crossings at least %.1f -> %.1f SP apart' % (len(out), Ls[0] / SP, Ls[-1] / SP, sharp(out[0][0]), sharp(out[-1][0]), room(*out[0]), room(*out[-1])))
assert TG.dg(*out[-1])[1] == c0
far = wf(out[-1][0]) <= 0; print('   where the curve was to stay: moved by at most %.3f SP' % (cKDTree(B.dense(Y0 / g, 12)).query(out[-1][0][far])[0].max() / SP))
REV = os.environ.get('REV'); yrev = None
if REV:                                                             # the picture of reverse_arcs.py: the arcs undone one by one in the tidy picture before the 4-move K
    rv = pickle.load(open(REV, 'rb')); assert rv['K'] == K and rv['src'] == SRC; a_, b_ = change(R[tids[-1][2] - 1], R[seg[i4][1]], 'tidying %d -> 4-move scene' % r_) if False else (1.0, np.zeros(2))
    Yr, zr = rv['pics'][-1]; Yr = back(Yr, acc)
    def reroot(Y_, z_):
        """the same closed curve with another first point, so that its code is c0 (the code is read from the first point on)"""
        ex = TG.extract(Y_, z_); ps = sorted(p[0] for p in ex['passes']); S = np.r_[0, np.cumsum(np.linalg.norm(np.diff(np.vstack([Y_, Y_[:1]]), axis=0), axis=1))]; best = None
        for k in range(len(ps)):
            mid = ((ps[k] + ps[(k + 1) % len(ps)] + (S[-1] if k == len(ps) - 1 else 0)) / 2) % S[-1]; i0 = int(np.searchsorted(S, mid)) % len(Y_); Yk, zk = np.roll(Y_, -i0, 0), np.roll(z_, -i0)
            if TG.dg(Yk, zk)[1] == c0:
                d_ = float(np.linalg.norm(Yk[0] - Q[0])); best = (d_, Yk, zk) if best is None or d_ < best[0] else best
        return best
    # the picture of the backward run is the diagram after the 4-move K-1; before it, the crossings that this 4-move changes are the other way
    from itertools import combinations
    from geom import zprofile
    PAIR = []
    def prez(Y_, z_):
        """heights of the picture for the diagram before the 4-move K-1"""
        ex_ = TG.extract(Y_, z_)
        if TG.code(ex_) == c0: return z_
        sw = lambda S_: [((p[0], p[1], 'under' if p[2] == 'over' else 'over') + tuple(p[3:])) if p[1] in S_ else p for p in ex_['passes']]
        for S_ in PAIR + list(combinations(range(ex_['n']), 2)) + list(combinations(range(ex_['n']), 3)):
            z2 = zprofile(Y_, sw(set(S_)), ex_['total'])
            if TG.dg(Y_, z2)[1] == c0:
                if S_ not in PAIR: PAIR.insert(0, S_)
                return z2
        raise AssertionError('no two or three crossings of the picture of the arcs undone give the diagram before the 4-move when they are changed')
    zr = prez(Yr, zr); print('arcs undone: the diagram before the 4-move %d is this picture with the crossings %s changed' % (K - 1, PAIR[0] if PAIR else ()))
    hist = [(back(P_, acc), z_) for P_, z_ in rv.get('hist0', [])]; hist = [(P_ / g, prez(P_, z_)) for P_, z_ in hist]
    if len(hist) > 40: hist = [hist[i] for i in np.unique(np.round(np.linspace(0, len(hist) - 1, 40)).astype(int))]
    rr = (0.0, Yr, zr)
    Yr, zr = rr[1], rr[2]
    d_ = cKDTree(B.dense(Yr, 12)).query(Y0[~off])[0] / g / SP; print('arcs undone in the tidy picture: the strands that are not moved, carried picture against it: median %.2f, 90 %% %.2f, largest %.2f SP' % (np.median(d_), np.percentile(d_, 90), d_.max()))
    print('   sharpest turn within 1 SP %.0f degrees; crossings at least %.1f SP apart; length %.0f SP' % (sharp(Yr / g), room(Yr / g, zr), TG.even(Yr / g, 0.25 * SP)[2] / SP))
    yrev = hist + [(Yr / g, zr)]
    if env('BROOM', '1'):                                           # room for the old arcs: they and the strands next to them are tightened with the usual distance between strands
        X4 = back(R[seg[i4][1]]['P'].astype(float), acc); dd = cKDTree(B.dense(X4, 12)).query(Yr)[0] / g / SP; oa = Yr[dd > env('BOLD', '0.3')] / g; tro = cKDTree(oa)
        wo = lambda Tp: (lambda x: x * x * (3 - 2 * x))(np.clip((r1 - tro.query(Tp)[0] / SP) / (r1 - r0), 0, 1))
        o2, L2 = TG.tighten(Yr / g, zr, rep=env('REP', '2.7'), phases=((0.44, 0.06, 96), (1.3, 0.13, int(env('BSTEPS', '480'))), (0.44, 0.05, 160)), wfun=wo)
        mv_ = cKDTree(B.dense(Yr / g, 12)).query(o2[-1][0])[0] / SP
        print('room for the old arcs (%d of %d points are old arcs; weights from %.1f to %.1f SP): %d states; length %.0f -> %.0f SP; sharpest turn within 1 SP %.0f -> %.0f degrees; crossings at least %.1f -> %.1f SP apart; the curve moved by up to %.1f SP (median %.2f)' % ((dd > env('BOLD', '0.3')).sum(), len(Yr), r0, r1, len(o2), L2[0] / SP, L2[-1] / SP, sharp(o2[0][0]), sharp(o2[-1][0]), room(*o2[0]), room(*o2[-1]), mv_.max(), np.median(mv_)))
        assert TG.dg(*o2[-1])[1] == c0; yrev.append(o2[-1])
sh = (Y0 - Q).mean(0) / g if env('BSHIFT', '1') else np.zeros(2)       # the picture as a whole stays where it is: the mean way of the points is taken out
print('mean way of the points %s SP taken out; largest way of a point then %.1f SP' % (np.round(sh / SP, 2), np.linalg.norm(Y0 / g - sh - Q / g, axis=1).max() / SP))
st = [(Q / g, z)] + [(Zk / g - sh * (k + 1) / len(Z), z) for k, Zk in enumerate(Z)] + [(out[len(out) // 2][0] - sh, out[len(out) // 2][1]), (out[-1][0] - sh, out[-1][1])]
alt = None
if yrev is not None: alt = st[:-2] + [(y_[0] - sh, y_[1]) for y_ in yrev]; st = [st[0]] + st[-2:] + [(y_[0] - sh, y_[1]) for y_ in yrev]     # first without the carried pictures (their old arcs have corners)
pickle.dump(dict(K=K, g=g, states=st, states_alt=alt, c0=c0, ghost=gh, n_tidy=r_, src=SRC), open(OUT, 'wb'))
print('written', OUT, 'states', len(st))
