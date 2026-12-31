"""pend_way3.py DUMP WAYS OUT: the direct way (straight steps) with its narrow places opened: where two strands come closer than DMIN, only
the points near that place are pushed apart (the rest of the picture keeps to the direct way)"""
import sys, pickle, numpy as np, os
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
import guided as GD, straight as W, tight as TG
from anim_tight import quality, SP
from scipy.spatial import cKDTree
from scipy.ndimage import gaussian_filter1d
s0, tgt, c0, g = pickle.load(open(sys.argv[1], 'rb')); st = pickle.load(open(sys.argv[2], 'rb'))[os.environ.get('WAYNAME', 'steps2')][2]
DMIN = float(os.environ.get('DMIN', '0.9')); SIG = float(os.environ.get('PSIG', '2.5'))
room = lambda o: quality(o[0], o[1], SP)
def push(o):
    P, z = o; P = P.copy()
    for it in range(60):
        q = room((P, z))
        if q['dss'] >= DMIN: return (P, z), it
        x = np.asarray(q['where_dss'], float); n = len(P); S = np.r_[0, np.cumsum(np.linalg.norm(np.diff(np.vstack([P, P[:1]]), axis=0), axis=1))]; tot = S[-1]; S = S[:-1]
        d = np.linalg.norm(P - x, axis=1); i = int(d.argmin()); far = np.minimum(np.abs(S - S[i]), tot - np.abs(S - S[i])) > 3 * SP; cand = np.where(far)[0]; j = int(cand[np.linalg.norm(P[cand] - P[i], axis=1).argmin()])
        v = P[i] - P[j]; dist = np.linalg.norm(v)
        if dist < 1e-9: return None, it
        v /= dist; amt = min(0.25 * SP, (DMIN * SP - dist) / 2 + 0.03 * SP)
        for k, sg in ((i, 1.0), (j, -1.0)):
            a = np.minimum(np.abs(S - S[k]), tot - np.abs(S - S[k])) / SP; w = np.exp(-a * a / (2 * SIG * SIG)); P2 = P + sg * amt * w[:, None] * v
            z2 = W.height(P2, (P, z))
            if z2 is None or TG.dg(P2, z2)[1] != c0: continue
            P, z = P2, z2
    q = room((P, z)); return ((P, z), 60) if q['dss'] >= DMIN - 0.15 else (None, 60)
out = [st[0]]; bad = 0
for k in range(1, len(st) - 1):
    r, it = push(st[k])
    if r is None: bad += 1; r = st[k]
    out.append(r)
out.append(st[-1]); rr = [room(o)['dss'] for o in out]; print('rooms:', ' '.join('%.2f' % x for x in rr), '; states not opened:', bad)
pc = [W.way([out[k], out[k + 1]], c0) for k in range(len(out) - 1)]; print('steps that are not straight:', sum(None in p for p in pc))
pickle.dump(out, open(sys.argv[3], 'wb'))
