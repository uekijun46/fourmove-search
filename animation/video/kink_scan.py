"""kink_scan.py O [TH]: corners of the curve in every frame of the animation: the turn between the chords over 0.5 SP before and after a point.
Prints, per part and scene, the stretches of time with a corner over TH degrees (default 50) and where it is (screen)."""
import sys, pickle, numpy as np
import bclib as B
SP = 0.02; O = sys.argv[1] if len(sys.argv) > 1 else None; TH = float(sys.argv[2]) if len(sys.argv) > 2 else 50.0; W = float(sys.argv[3]) if len(sys.argv) > 3 else 0.5
def corners(P, w=W * SP, h=0.1 * SP):
    Q = np.vstack([P, P[:1]]); S = np.r_[0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]; t = np.arange(0, S[-1], h); R = np.c_[np.interp(t, S, Q[:, 0]), np.interp(t, S, Q[:, 1])]
    k = int(round(w / h)); a = R - np.roll(R, k, 0); b = np.roll(R, -k, 0) - R; c = (a * b).sum(1) / np.maximum(1e-12, np.linalg.norm(a, axis=1) * np.linalg.norm(b, axis=1)); return R, np.degrees(np.arccos(np.clip(c, -1, 1)))
if __name__ == '__main__':
    import os
    L = [len(pickle.load(open(f'{O}/part_{k:02d}.pkl', 'rb'))) if os.path.exists(f'{O}/part_{k:02d}.pkl') else 0 for k in range(18)]; n0 = [sum(L[:k]) for k in range(18)]; tm = lambda f: '%d:%04.1f' % ((f / 30) // 60, (f / 30) % 60); tot = 0; worst = []
    import os
    for k in ([int(x) for x in os.environ['PARTS'].split(',')] if os.environ.get('PARTS') else range(1, 18)):
        rec = pickle.load(open(f'{O}/part_{k:02d}.pkl', 'rb')); A = np.zeros(len(rec)); X = [None] * len(rec)
        for i, r in enumerate(rec):
            P = np.asarray(r['P'], float)
            if len(P) < 8: continue
            R, t = corners(P)
            if r.get('cut') is not None:                             # the piece that is cut out in a twist is not drawn: its straight chord is no corner
                cm = np.unpackbits(r['cut'], count=len(P)).astype(bool)
                if cm.any():
                    from scipy.spatial import cKDTree
                    cm = cm | np.roll(cm, 1) | np.roll(cm, -1); t[cKDTree(P[cm]).query(R)[0] < 1.2 * SP] = 0.0
                    Q_ = np.vstack([P, P[:1]]); lg = np.linalg.norm(np.diff(Q_, axis=0), axis=1); big = np.flatnonzero(lg > 2.0 * SP)      # (and a long straight chord)
                    for b_ in big: t[np.linalg.norm(R - P[b_], axis=1) < 1.2 * SP] = 0.0; t[np.linalg.norm(R - Q_[b_ + 1], axis=1) < 1.2 * SP] = 0.0
            j = int(np.argmax(t)); A[i] = t[j]; X[i] = (R[j] - np.asarray(r['c'])) * r['s']
        for name, a, b in B.runs(rec):
            m = A[a:b] > TH
            if not m.any(): continue
            i = a; 
            while i < b:
                if A[i] <= TH: i += 1; continue
                j = i
                while j < b and A[j] > TH: j += 1
                q = i + int(np.argmax(A[i:j])); tot += j - i; worst.append((A[q], k, name, n0[k] + q))
                print('part %2d %-22s %s-%s (%3d frames): up to %3.0f degrees at screen (%4.0f, %4.0f)' % (k, name[:22], tm(n0[k] + i), tm(n0[k] + j), j - i, A[q], X[q][0], X[q][1])); i = j
    print('frames with a corner over %.0f degrees: %d of %d' % (TH, tot, sum(L)))
