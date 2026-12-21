"""2-bridge knots as targets for mitm.py.

A 2-bridge knot b(p, q) (p odd) is 4-move trivial: a 4-move changes one term of a continued fraction by 4.
`fractions(cmax)` lists one (p, q) for every 2-bridge knot of crossing number at most cmax, up to mirror image
(q ~ -q) and the symmetry q ~ q^{-1} mod p; its crossing number is the sum of the terms of the continued fraction
of p/q with all terms positive.  `python3 twobridge.py OUT CMIN CMAX [JOBS]` writes OUT/targets2b_CMIN_CMAX.npy (khash of
spherogram's diagram of RationalTangle(p, q).numerator_closure()) and the labels ('2B', p, q).
"""
import os, sys, pickle, warnings
from math import gcd
warnings.filterwarnings('ignore')


def cf_value(a):
    """p/q for [a1; a2, ..., ak] = a1 + 1/(a2 + ...)."""
    p, q = a[-1], 1
    for x in reversed(a[:-1]):
        p, q = x * p + q, p
    return p, q


def canon(p, q):
    q %= p
    qs = {q, p - q}
    qi = pow(q, -1, p)
    qs |= {qi, p - qi}
    return p, min(qs)


def compositions(c):
    """sequences of positive integers with sum c and last term >= 2 (the canonical continued fractions)."""
    def rec(rem, pre):
        if rem == 0:
            if pre and pre[-1] >= 2:
                yield list(pre)
            return
        for x in range(1, rem + 1):
            pre.append(x)
            yield from rec(rem - x, pre)
            pre.pop()
    yield from rec(c, [])


def fractions(cmin, cmax):
    out = {}
    for c in range(max(cmin, 3), cmax + 1):
        for a in compositions(c):
            if len(a) == 1 and a[0] < 3:
                continue
            p, q = cf_value(a)
            if p % 2 == 0 or q == 0:
                continue
            k = canon(p, q)
            out.setdefault(k, c)
    return out


def key_of(pq):
    import spherogram
    from fm import link_to_diag
    from mitm import khash
    p, q = pq
    L = spherogram.RationalTangle(p, q).numerator_closure()
    D = link_to_diag(L)
    return pq, khash(*D)


if __name__ == '__main__':
    import numpy as np
    from multiprocessing import Pool
    out, cmin, cmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    jobs = int(sys.argv[4]) if len(sys.argv) > 4 else os.cpu_count()
    fr = fractions(cmin, cmax)
    print(len(fr), 'two-bridge knots', flush=True)
    rows, labs = [], []
    with Pool(jobs) as pool:
        for i, (pq, h) in enumerate(pool.imap_unordered(key_of, sorted(fr), chunksize=200)):
            if h is not None:
                rows.append(h); labs.append(('2B', pq[0], pq[1], fr[pq]))
            if i % 20000 == 0:
                print(i, flush=True)
    tag = f'targets2b_{cmin}_{cmax}'
    np.save(os.path.join(out, tag + '.npy'), np.array(rows, dtype=np.int64))
    pickle.dump(labs, open(os.path.join(out, tag + '.labels.pkl'), 'wb'))
    print('done', len(rows), flush=True)
