"""Is the double of one rational tangle 4-move equivalent (rel boundary) to the double of another?

A necessary condition: the Kauffman brackets at A = zeta16^j (j odd) of the two 8-ended doubled tangles agree up to
a unit of modulus 1 (a 4-move multiplies the bracket of a tangle by A^{+-4}; a change of the band twists by 4
half twists is a 4-move, so band twists sigma_1^s sigma_3^t at the bottom are allowed with s, t in 0..3).

Tangles are elements of the Temperley-Lieb planar algebra on 2n boundary points of a disk (n = 2 for the companion,
n = 4 for the double), written as (n, n)-tangles: bottom points 0..n-1 (left to right), top points n..2n-1 (left to
right).  Rotation by a quarter turn of the companion's disk is a cyclic shift by one boundary point of the
companion (two points of the double).
"""
import cmath, itertools, sys
from tl_ring import mul, ident, e


def cyc(n):
    """position (0..2n-1 in the (n,n) labelling) -> cyclic position counterclockwise from the bottom left."""
    f = {}
    for i in range(n):
        f[i] = i                       # bottom, left to right
        f[n + i] = 2 * n - 1 - i       # top, left to right = cyclic 2n-1 .. n
    return f


def rotate(X, n, k):
    """Rotate every diagram by k cyclic positions."""
    f = cyc(n)
    g = {v: u for u, v in f.items()}
    out = {}
    for m, c in X.items():
        new = [None] * (2 * n)
        for p in range(2 * n):
            q = m[p]
            P = g[(f[p] + k) % (2 * n)]
            Q = g[(f[q] + k) % (2 * n)]
            new[P] = Q
        out[tuple(new)] = out.get(tuple(new), 0) + c
    return out


def braid(word, n, A):
    d = -A ** 2 - A ** -2
    X = {ident(n): 1}
    for g in word:
        i = abs(g)
        s = A if g > 0 else 1 / A
        X = mul(X, {ident(n): s, e(i, n): 1 / s}, n, d)
    return X


XW = [2, 1, 3, 2]


def twist(k, doubled, n, A):
    if doubled:
        w = (XW * abs(k)) if k > 0 else [-x for x in reversed(XW)] * abs(k)
    else:
        w = [1] * k if k > 0 else [-1] * (-k)
    return braid(w, n, A)


def rational(seq, doubled, A):
    """seq = (a1, ..., am): T = twist(a1) . rot(twist(a2) . rot(twist(a3) ...)) (rot = quarter turn)."""
    n = 4 if doubled else 2
    d = -A ** 2 - A ** -2
    r = 2 if doubled else 1
    T = {ident(n): 1}
    for k, a in enumerate(reversed(seq)):
        T = mul(T, twist(a, doubled, n, A), n, d) if k == 0 else mul(rotate(T, n, r), twist(a, doubled, n, A), n, d)
    return T


def vec(T, keys):
    return [T.get(k, 0) for k in keys]


def proportional(u, v, tol=1e-7):
    """u = lambda v with |lambda| = 1 ?"""
    k = max(range(len(v)), key=lambda i: abs(v[i]))
    if abs(v[k]) < tol:
        return all(abs(x) < tol for x in u)
    lam = u[k] / v[k]
    if abs(abs(lam) - 1) > 1e-6:
        return False
    return all(abs(x - lam * y) < 1e-6 * (1 + abs(x)) for x, y in zip(u, v))


def main():
    roots = [cmath.exp(2j * cmath.pi * j / 16) for j in (1, 3, 5, 7)]
    seqs = [()]
    for L in (1, 2, 3):
        seqs += list(itertools.product([a for a in range(-5, 6) if a != 0], repeat=L))
    targets = {'X^3 (twist region of 5_2)': (3,), 'X^2 (clasp)': (2,), '[3,2]': (3, 2), '[2,3]': (2, 3)}
    for name, tg in targets.items():
        hits = []
        T0s = [rational(tg, True, A) for A in roots]
        Bs = {(a, b): [braid([1] * a + [3] * b, 4, A) for A in roots] for a in range(4) for b in range(4)}
        for s in seqs:
            if s == tg:
                continue
            T1s = [rational(s, True, A) for A in roots]
            for ab, B in Bs.items():
                if all(proportional(vec(T0, ks), vec(C, ks)) for T0, C, ks in
                       ((T0, C, sorted(set(T0) | set(C))) for T0, C in
                        ((T0s[i], mul(B[i], T1s[i], 4, -roots[i] ** 2 - roots[i] ** -2)) for i in range(4)))):
                    hits.append((s, ab))
                    break
        print(name, ': doubles with proportional brackets (up to band twists):', hits[:40], flush=True)


if __name__ == '__main__':
    main()
