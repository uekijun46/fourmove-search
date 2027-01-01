"""backcalc3.py RUN K UNI OUT: the adjustment in advance for part K, from the pictures that the generator dumped (TDUMP).

UNI (of union.py) holds the pictures X_r, ..., X_j of part K: the tidy picture before the 4-move K with the arc moves undone one by
one, each with room.  The last of them is the picture from which the arc moves of part K need no tidying between them.

mode 'glob' (part 3, the first arc move is not undone): OUT = dict(target = this picture); anim_local.py with GLOBADJ=OUT lets the
first tightening of the whole curve end there.

else: the picture Q at which the adjustment starts is taken from RUN/tdump_{K-1}.pkl: the end of the last tidying of part K-1 with no
arc move after it (before a 4-move that changes two crossings, or after a 4-move 3 -> 1), or, if part K-1 has no tidying, the picture
before its 4-move.  The target is put so that its centre of mass is that of Q (pictures of different scenes are only known up to a
shift).  OUT = dict(g, states = [Q, target]); anim_local.py with BACK=OUT goes on from Q to the target."""
import sys, os, pickle, numpy as np
import tight as TG
from itertools import combinations
from geom import zprofile
RUN, K, UNI, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]; MODE = os.environ.get('BCMODE', 'std'); SP = 0.02


def cen(Pk):
    Q = np.vstack([Pk, Pk[:1]]); d = np.linalg.norm(np.diff(Q, axis=0), axis=1); return ((Q[:-1] + Q[1:]) / 2 * d[:, None]).sum(0) / d.sum()


u = pickle.load(open(UNI, 'rb')); assert u['K'] == K; Y, zY = u['pics'][-1]; Y = np.asarray(Y, float) / u['g']; zY = np.asarray(zY, float)
leng = lambda P_: TG.even(P_, 0.25 * SP)[2] / SP
if MODE == 'glob':
    pickle.dump(dict(K=K, target=(Y, zY), code=TG.dg(Y, zY)[1]), open(OUT, 'wb')); print('written', OUT, '(the picture after the first arc move, length %.0f SP)' % leng(Y)); sys.exit(0)
td = pickle.load(open(f'{RUN}/tdump_{K - 1:02d}.pkl', 'rb')); ti = [t for t in td if t['kind'] == 'tidy' and t['last']]; t = ti[-1] if ti else [t for t in td if t['kind'] == 'pre4'][-1]
Q, zq, g = t['P'], t['z'], t['g']; c0 = TG.dg(Q, zq)[1]
print('part %d: %d pictures dumped (%s); the adjustment starts at the %s, factor %.4f, length %.0f SP' % (K - 1, len(td), ' '.join(x['kind'] + ('' if x['last'] else '*') for x in td), 'end of the last tidying' if ti else 'picture before the 4-move', g, leng(Q)))
PAIR = []; CL = []                                                 # the two crossings that the 4-move K-1 changes, and where they lie in the target
def prez(Y_, z_):
    """heights of the picture for the diagram of Q (before a 4-move that changes two crossings, these two are the other way)"""
    if TG.dg(Y_, z_)[1] == c0: return z_
    ex_ = TG.extract(Y_, z_)
    sw = lambda S_: [((p[0], p[1], 'under' if p[2] == 'over' else 'over') + tuple(p[3:])) if p[1] in S_ else p for p in ex_['passes']]
    fit = []
    for S_ in list(combinations(range(ex_['n']), 2)):
        z2 = zprofile(Y_, sw(set(S_)), ex_['total'])
        if TG.dg(Y_, z2)[1] == c0: fit.append((S_, z2))
    if len(fit) > 1:                                                # several pairs give the diagram: the pair must be the one that the 4-move K-1 changes (the crossings of its clasp in the sequence)
        from record import isomorphism
        Bt, tw = pickle.load(open('chain16.pkl', 'rb'))['steps'][K - 2]['twist'][:2]; keep = []
        for S_, z2 in fit:
            e2 = TG.extract(Y_, z2); iso = isomorphism((Bt[0], Bt[1]), (e2['n'], e2['adj']))
            if iso is None: continue
            tG = {iso((c, 0))[0] for c in range(Bt[0]) if Bt[2][c] in set(tw)}; x1 = {c: np.mean([Y_[p[3]] for p in ex_['passes'] if p[1] == c], 0) for c in S_}; x2 = {c: np.mean([Y_[p[3]] for p in e2['passes'] if p[1] == c], 0) for c in tG}
            if len(tG) == 2 and all(min(np.linalg.norm(x1[c] - v) for v in x2.values()) < 0.5 * SP for c in S_): keep.append((S_, z2))
        print('target: %d pairs of crossings give the diagram before the 4-move %d; %d of them are the clasp of this 4-move' % (len(fit), K - 1, len(keep))); fit = keep or fit
    if fit: PAIR.append(fit[0][0]); CL.extend(np.mean([Y_[p[3]] for p in ex_['passes'] if p[1] == c], 0) for c in fit[0][0]); return fit[0][1]
    raise AssertionError('the target is not the diagram of the picture at which the adjustment starts, also not with two crossings changed')
zY = prez(Y, zY); print('target: %s; length %.0f SP' % ('the same diagram' if not PAIR else 'the diagram with the crossings %s changed' % (PAIR[0],), leng(Y)))
import straight as W
if W.pair((Q, zq), (Y, zY)) is None:                                # the same curve, run through the other way
    Y, zY = Y[::-1].copy(), zY[::-1].copy(); print('target: the points are taken in the other direction (%s)' % ('paired now' if W.pair((Q, zq), (Y, zY)) is not None else 'still not paired'))
sh = cen(Q) - cen(Y); Y = Y + sh
if W.pair((Q, zq), (Y, zY)) is not None and CL and np.abs(np.asarray(CL)).max() < 1e9:
    pass
clasp = [np.asarray(x, float) + sh for x in CL] if CL else None          # (the shift does not depend on the direction of the points)
pickle.dump(dict(K=K, g=g, states=[(Q, zq), (Y, zY)], states_alt=None, c0=c0, src=RUN, clasp=clasp), open(OUT, 'wb')); print('written', OUT)
