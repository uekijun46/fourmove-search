"""Kauffman bracket skein class of C u (ring) in the solid torus V = S^3 - ring, at A = exp(2 pi i j / 16).

For the closed braid of `word` (n strands) with a ring around strands 1..4 at the bottom, cutting V along the disk
of the ring gives the (4,4)-tangle tr_{5..n}(<word>) (partial closure of the strands 5..n).  In the skein module
Z[A^{+-1}][z] of V the coefficient of z^4 is the coefficient of the identity diagram of TL_4.  A 4-move (A^16 = 1:
sigma^4 = A^4 in TL_2) and a change of framing multiply the class by a unit of modulus 1, so
|coefficient of z^4| is an invariant of 4-moves in V.  For a closed 4-braid with axis the ring it is |A^e| = 1.

usage: python3 tl_ring.py      (prints |z^4|, |z^2|, |z^0| coefficients for the cables of 4_1 and 5_2)
"""
import cmath
from functools import lru_cache


def compose(top, bot, n):
    """`bot` stacked below `top` (diagrams: m[p] = partner of p; points 0..n-1 bottom, n..2n-1 top).
    Returns (diagram, number of closed loops)."""
    def nbrs(v):
        side, p = v
        m = bot if side == 'B' else top
        out = [(side, m[p])]
        if side == 'B' and p >= n:
            out.append(('T', p - n))
        if side == 'T' and p < n:
            out.append(('B', p + n))
        return out
    ext = [('B', p) for p in range(n)] + [('T', p) for p in range(n, 2 * n)]
    lab = {('B', p): p for p in range(n)}
    lab.update({('T', p): p for p in range(n, 2 * n)})
    res = [None] * (2 * n)
    seen = set()
    for v in ext:
        if v in seen:
            continue
        prev, cur = None, v
        seen.add(v)
        while True:
            nx = [w for w in nbrs(cur) if w != prev or len(nbrs(cur)) == 1]
            # choose the neighbour that is not where we came from
            cand = [w for w in nbrs(cur) if w != prev]
            if not cand:
                cand = nbrs(cur)
            prev, cur = cur, cand[0]
            seen.add(cur)
            if cur in lab and cur != v:
                break
        res[lab[v]] = lab[cur]; res[lab[cur]] = lab[v]
    loops = 0
    for p in range(n, 2 * n):
        v = ('B', p)
        if v in seen:
            continue
        loops += 1
        prev, cur = None, v
        while cur not in seen:
            seen.add(cur)
            cand = [w for w in nbrs(cur) if w != prev]
            prev, cur = cur, cand[0]
    return tuple(res), loops


def ident(n):
    return tuple([i + n for i in range(n)] + [i for i in range(n)])


def e(i, n):
    """TL generator e_i (1-based): cup/cap on strands i, i+1."""
    m = list(ident(n))
    a, b = i - 1, i
    m[a], m[b] = b, a
    m[n + a], m[n + b] = n + b, n + a
    return tuple(m)


def mul(X, Y, n, d):
    """X below Y? We read words bottom to top: product w = g1 g2 ... gk with g1 at the bottom."""
    out = {}
    for dx, cx in X.items():
        for dy, cy in Y.items():
            dz, l = compose(dy, dx, n)
            out[dz] = out.get(dz, 0) + cx * cy * d ** l
    return {k: v for k, v in out.items() if abs(v) > 1e-12}


def bracket_word(word, n, A):
    d = -A ** 2 - A ** -2
    X = {ident(n): 1}
    for g in word:
        i = abs(g)
        s = A if g > 0 else 1 / A
        Y = {ident(n): s, e(i, n): 1 / s}
        X = mul(X, Y, n, d)
    return X, d


def partial_close(X, n, keep, d):
    """Close strands keep..n-1 (0-based): bottom point j joined to top point n+j for j >= keep."""
    out = {}
    for m, c in X.items():
        def nbrs(p):
            o = [m[p]]
            j = p if p < n else p - n
            if j >= keep:
                o.append(p + n if p < n else p - n)
            return o
        ext = [p for p in range(2 * n) if (p if p < n else p - n) < keep]
        res, seen = {}, set()
        for v in ext:
            if v in seen:
                continue
            prev, cur = None, v
            seen.add(v)
            while True:
                cand = [w for w in nbrs(cur) if w != prev] or nbrs(cur)
                prev, cur = cur, cand[0]
                seen.add(cur)
                if cur in ext and cur != v:
                    break
            res[v] = cur; res[cur] = v
        loops = 0
        for p in range(2 * n):
            if p in seen:
                continue
            loops += 1
            prev, cur = None, p
            while cur not in seen:
                seen.add(cur)
                cand = [w for w in nbrs(cur) if w != prev] or nbrs(cur)
                prev, cur = cur, cand[0]
        rl = {}
        for j in range(keep):
            rl[j] = j; rl[n + j] = keep + j
        key = [None] * (2 * keep)
        for p, q in res.items():
            key[rl[p]] = rl[q]
        key = tuple(key)
        out[key] = out.get(key, 0) + c * d ** loops
    return out


def skein_V(word, n, A):
    """Coefficients of z^4, z^2, z^0 of the class of the knot in V (up to a unit)."""
    X, d = bracket_word(word, n, A)
    T = partial_close(X, n, 4, d)
    co = {4: 0, 2: 0, 0: 0}
    for m, c in T.items():
        ess, triv = annulus_circles(m)
        co[ess] += c * d ** triv
    return co


def annulus_circles(m, n=4):
    """(essential, contractible) circles of the annular closure of the TL_n diagram m (top n+j joined to bottom
    j around the annulus; passing a closure arc from top to bottom counts +1)."""
    seen = set()
    ess = triv = 0
    for p0 in range(2 * n):
        if p0 in seen:
            continue
        wind, cur = 0, p0
        while True:
            seen.add(cur)
            q = m[cur]                     # along the diagram
            seen.add(q)
            if q >= n:                     # closure arc from top q to bottom q - n
                cur = q - n; wind += 1
            else:                          # closure arc from bottom q to top q + n
                cur = q + n; wind -= 1
            if cur == p0:
                break
        if wind == 0:
            triv += 1
        else:
            ess += 1
    return ess, triv


if __name__ == '__main__':
    from braid_search import cable_word
    for q in (1, -1, 3):
        for nm, w in (('4_1', [-1, 2, -1, 2]), ('5_2', [1, 1, 1, 2, -1, 2]), ('3_1 (2-braid)', [1, 1, 1])):
            word = cable_word(w, q)
            n = max(abs(x) for x in word) + 1
            if n < 4:
                continue
            vals = []
            for j in (1, 3, 5, 7):
                A = cmath.exp(2j * cmath.pi * j / 16)
                co = skein_V(word, max(n, 4), A)
                vals.append(tuple(round(abs(co[k]), 4) for k in (4, 2, 0)))
            print(f'C_(2,{q})({nm}) with the ring around strands 1-4: |z^4|,|z^2|,|z^0| at A = zeta16^j, j=1,3,5,7:', vals)
    # closed 4-braid check
    A = cmath.exp(2j * cmath.pi / 16)
    for w in ([1, 2, 3], [1, 2, 3] * 9, [1, -2, 3, 2, 2, -1]):
        co = skein_V(w, 4, A)
        print('closed 4-braid', w[:12], '|z^4| =', round(abs(co[4]), 6))
