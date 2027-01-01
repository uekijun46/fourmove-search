"""Numerical Alexander polynomial |Delta(t)| of a knot diagram (n, adj)."""
import numpy as np, cmath


def arcs_and_rows(n, adj):
    # edges: key = frozenset of the two darts
    eid = {}
    for d, e in adj.items():
        k = frozenset((d, e))
        if k not in eid:
            eid[k] = len(eid)
    edge_at = {d: eid[frozenset((d, adj[d]))] for d in adj}
    par = list(range(len(eid)))

    def find(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for c in range(n):
        a, b = find(edge_at[(c, 1)]), find(edge_at[(c, 3)])
        par[a] = b
    # orientation: traverse
    enter = {}   # (c, strand) -> entering slot
    d = (0, 0)
    start = d
    steps = 0
    while True:
        c2, i2 = adj[d]
        strand = i2 % 2
        enter[(c2, strand)] = i2
        d = (c2, (i2 + 2) % 4)
        steps += 1
        if d == start or steps > 4 * n:
            break
    if len(enter) != 2 * n:
        return None
    roots = sorted({find(x) for x in range(len(eid))})
    ridx = {r: k for k, r in enumerate(roots)}
    rows = []
    for c in range(n):
        o = ridx[find(edge_at[(c, 1)])]
        uin = enter[(c, 0)]
        a = ridx[find(edge_at[(c, uin)])]
        b = ridx[find(edge_at[(c, (uin + 2) % 4)])]
        oin = enter[(c, 1)]
        pos = (uin == 0 and oin == 3) or (uin == 2 and oin == 1)
        rows.append((o, a, b, pos))
    return len(roots), rows


def alex_abs(n, adj, t):
    if n == 0:
        return 1.0
    r = arcs_and_rows(n, adj)
    if r is None:
        return None
    m, rows = r
    M = np.zeros((n, m), dtype=complex)
    for k, (o, a, b, pos) in enumerate(rows):
        if pos:   # b = o a o^-1
            M[k, o] += 1 - t; M[k, a] += t; M[k, b] += -1
        else:     # b = o^-1 a o  (row multiplied by t)
            M[k, o] += t - 1; M[k, a] += 1; M[k, b] += -t
    return abs(np.linalg.det(M[1:, 1:]))


ZETAS = [1j, cmath.exp(2j * cmath.pi / 3), cmath.exp(2j * cmath.pi / 5), cmath.exp(2j * cmath.pi / 6)]


def alex_score(n, adj):
    s = 0.0
    for z in ZETAS:
        v = alex_abs(n, adj, z)
        if v is None:
            return 50.0
        s += abs(np.log(max(v, 1e-9)))
    return s
