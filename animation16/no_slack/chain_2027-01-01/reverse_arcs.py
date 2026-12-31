"""reverse_arcs.py SRC K OUT: the arc moves before the 4-move K, played backwards from the picture before this 4-move, without tidying.

The picture before the 4-move K in the run SRC is tidy.  From it, the last arc move is undone (its arc goes back to where the diagram
before it has it; the program lays it as it lays every arc: taut, away from the crossings), then the one before, and so on.  The
result is a picture of the diagram before the first arc move in which all strands except the moved arcs lie as in the tidy picture.
OUT: this picture and the pictures between (coordinates of the frames of the 4-move scene of SRC)."""
import sys, os, pickle, numpy as np
SRC, K, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]
sys.argv = [sys.argv[0], '/tmp/tight/rev_tmp']
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
import anim_local as L
from anim_local import T, A, M, G, SP, X
import bclib as B
from scipy.spatial import cKDTree

A.LOGF = open('/tmp/tight/rev_tmp/motion.log', 'a')
C = pickle.load(open('/home/claude/w16/chain16.pkl', 'rb')); st = C['steps'][K - 1]; arcs = st['arcs']; r_ = len(arcs)
D = [a[0] for a in arcs] + [st['twist'][0]]                          # D[0], ..., D[r]: the diagrams before, between and after the arc moves
R = pickle.load(open(f'{SRC}/part_{K:02d}.pkl', 'rb')); seg = B.runs(R); i4 = [i for i, s in enumerate(seg) if '4-move' in s[0]][0]; f = R[seg[i4][1]]
P, z = f['P'].astype(float), f['z'].astype(float); assert A.iso_ok(P, z, D[r_]), 'the first frame of the 4-move scene is not the diagram before the 4-move'
rd = lambda k: float(open(f'{SRC}/factor_{k:02d}.txt').read().replace('np.float64(', '').replace(')', ''))
G[0] = rd(K + 1) if os.path.exists(f'{SRC}/factor_{K + 1:02d}.txt') else rd(K)
if abs(rd(K) - G[0]) > 1e-9: print('note: the factor changes in part %d (%.4f -> %.4f); the one at its end is taken' % (K, rd(K), G[0]))
if os.environ.get('REVG'): G[0] = float(os.environ['REVG']); print('factor of the 4-move scene given: %.6f' % G[0])
STOP = int(os.environ.get('STOP', '0'))                             # the first STOP arc moves are not undone
g0 = float(G[0])                                                    # the factor of the 4-move scene: the pictures are kept in its coordinates
mv = M.Recorder(); mv.jumps = 0; mv.cam = A.R.Camera(); mv.cam.c, mv.cam.s = np.array(f['c'], float), float(f['s']); mv.rec = []; mv.acc = 0.0; mv.rate = 1.0
rev = []
for i in range(r_, STOP, -1):
    new = [l for l in D[i][2] if l not in set(D[i - 1][2])]          # the crossings on the arc as it lies after the move i
    assert new, f'arc move {i}: the arc has no crossing after the move; it cannot be named for the way back'
    rev.append((D[i], arcs[i - 1][1], new))
print('arc moves backwards:', [(d[0], k, h) for d, k, h in rev], '-> end', D[STOP][0])
def cen(Pk):
    """length and centre of mass of the closed polygon (of the line, not of its corners)"""
    Q = np.vstack([Pk, Pk[:1]]); d = np.linalg.norm(np.diff(Q, axis=0), axis=1); return float(d.sum()), ((Q[:-1] + Q[1:]) / 2 * d[:, None]).sum(0) / d.sum()
pdist = lambda A_, S: cKDTree(B.dense(S, 12)).query(A_)[0]
out = [(P.copy(), z.copy())]; P0 = P.copy(); acc = (1.0, np.zeros(2))       # acc: from the coordinates of the 4-move scene to the present ones
for j, fr in enumerate(rev):
    n0 = len(mv.rec); end = rev[j + 1][0] if j + 1 < len(rev) else D[STOP]; Pb = P.copy()
    P, z = X.reidemeister(mv, P, z, [fr], end, ('back', 'back'), ('', ''), tidy=False)
    F = mv.rec[n0]['P'].astype(float); (l0, m0), (l1, m1) = cen(Pb), cen(F); a = l1 / l0; b = m1 - a * m0      # the first frame of the scene shows the picture before it
    e0 = pdist(a * Pb + b, F).max()
    if e0 > 0.002:                                                  # (the first frame has the arc with other points: the corners are cut a little, the centre is not exactly the same)
        Dn = B.dense(F, 12); tr = cKDTree(Dn)
        for it in range(40):
            Y = a * Pb + b; d_, i_ = tr.query(Y); m_ = d_ <= np.sort(d_)[int(0.8 * len(Pb))]; x, y = Pb[m_], Dn[i_[m_]]; xm, ym = x.mean(0), y.mean(0); a = float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum()); b = ym - a * xm
    e1 = pdist(a * Pb + b, F); print(f'   first frame against the picture before: largest distance {e0:.4f} -> {e1.max():.4f}, 95 % within {np.percentile(e1, 95):.4f}')
    assert np.percentile(e1, 95) < 0.004, 'the first frame of the scene is not the picture before it'
    acc = (a * acc[0], a * acc[1] + b); Pk = (P - acc[1]) / acc[0]; d = pdist(Pk, P0); out.append((Pk, z.copy()))
    print(f'arc move {r_ - j} undone: {len(mv.rec) - n0} frames, factor {G[0]:.4f}; coordinates times {a:.4f} plus {np.round(b, 4)}; {100 * (d < 0.002).mean():.0f} % of the points lie on the tidy picture', flush=True)
assert A.iso_ok(P, z, D[STOP])
pickle.dump(dict(K=K, src=SRC, g=g0, stop=STOP, pics=out, frames=mv.rec), open(OUT, 'wb'), protocol=5)
print('written', OUT)
