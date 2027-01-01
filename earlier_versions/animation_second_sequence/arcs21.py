"""embed_arcs.py and pace.py with one more kind of path: if the new place of an arc winds around one of its own ends, the arc is
first unwound by a twist in a small disk around this end (a homeomorphism of the plane, so every state is a simple arc).

    python3 arcs21.py embed WORKDIR      python3 arcs21.py pace WORKDIR OUTDIR [1]"""
import sys, glob, math, os, pickle
import numpy as np
import embed_arcs as E
import pace


def twist(q, c, ang, R):
    d = q - c; r = np.linalg.norm(d, axis=1); x = np.clip(r / R, 0, 1); a = ang * (1 - x * x * (3 - 2 * x)); C, S = np.cos(a), np.sin(a)
    return c + np.stack([C * d[:, 0] - S * d[:, 1], S * d[:, 0] + C * d[:, 1]], 1)


def wrap(path):
    def f(o, r):
        w = path(o, r)
        if w is not None:
            return w
        L = np.linalg.norm(o[0] - o[-1]); best = None
        for c in (r[-1], r[0]):
            for ang in (2 * math.pi, -2 * math.pi):
                for R in (0.35 * L, 0.6 * L, 0.9 * L, 1.3 * L):
                    st = [twist(r, c, ang * t, R) for t in np.linspace(0, 1, 49)]
                    if not all(E.simple(s) for s in st):
                        continue
                    w = path(o, st[-1])
                    if w is not None:
                        n = sum(np.abs(a - b).max() for a, b in zip(w, w[1:]))
                        if best is None or n < best[0]:
                            best = (n, w + st[::-1][1:])
                        break
        return None if best is None else best[1]
    return f


E.path = wrap(E.path); pace.path = wrap(pace.path)
if __name__ == '__main__':
    if sys.argv[1] == 'embed':
        for f in sorted(glob.glob(sys.argv[2] + '/part_*.pkl')):
            rec = pickle.load(open(f, 'rb')); d, b = E.embed(rec)
            if d:
                pickle.dump(rec, open(f + '.tmp', 'wb'), protocol=5); os.replace(f + '.tmp', f)
            if d or b:
                print(os.path.basename(f), 'changed', d, 'not possible', b, flush=True)
    else:
        sys.argv = ['pace.py'] + sys.argv[2:]; pace.main()
