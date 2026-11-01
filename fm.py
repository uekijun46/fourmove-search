"""4-move engine on planar diagrams (adjacency of crossing slots).

A diagram is (n, adj) where adj[(c,i)] = (c',i') pairs slot i of crossing c
with slot i' of crossing c'.  Slots are counterclockwise; strand 0-2 is under.
"""
import warnings
warnings.filterwarnings("ignore")
import snappy, spherogram
from spherogram import Crossing, Link


def link_to_diag(L):
    idx = {c: k for k, c in enumerate(L.crossings)}
    adj = {}
    for c in L.crossings:
        for i in range(4):
            d, j = c.adjacent[i]
            adj[(idx[c], i)] = (idx[d], j)
    return len(L.crossings), adj


def diag_to_link(n, adj):
    X = [Crossing(k) for k in range(n)]
    done = set()
    for (c, i), (d, j) in adj.items():
        if (c, i) in done:
            continue
        X[c][i] = X[d][j]
        done.add((c, i)); done.add((d, j))
    return Link(X)


def faces(n, adj):
    seen = set(); out = []
    for c in range(n):
        for i in range(4):
            if (c, i) in seen:
                continue
            f = []; d = (c, i)
            while d not in seen:
                seen.add(d); f.append(d)
                p = adj[d]
                d = (p[0], (p[1] + 1) % 4)
            out.append(f)
    return out


POS = {+1: {'BL': 0, 'BR': 1, 'TR': 2, 'TL': 3},
       -1: {'BR': 0, 'TR': 1, 'TL': 2, 'BL': 3}}


def insert_twist(n, adj, dj, dk, sign, m=4):
    """Insert m half twists (sign +-1) between the edges starting at darts
    dj, dk, which must lie on a common face (as returned by faces)."""
    ej = {dj, adj[dj]}; ek = {dk, adj[dk]}
    if ej == ek:
        return None
    P, Q = adj[dj], dj
    R, S = adj[dk], dk
    new = dict(adj)
    for d in (P, Q, R, S):
        new.pop(d, None)
    pos = POS[sign]
    X = list(range(n, n + m))

    def link(a, b):
        new[a] = b; new[b] = a
    for t in range(m - 1):
        link((X[t], pos['TL']), (X[t + 1], pos['BL']))
        link((X[t], pos['TR']), (X[t + 1], pos['BR']))
    link((X[0], pos['BL']), S)
    link((X[0], pos['BR']), P)
    link((X[-1], pos['TL']), R)
    link((X[-1], pos['TR']), Q)
    return n + m, new


def ok_planar(n, adj):
    return len(faces(n, adj)) == n + 2


def simplify(n, adj, mode='global'):
    if n == 0:
        return 0, {}
    L = diag_to_link(n, adj)
    L.simplify(mode)
    if len(L.crossings) == 0:
        return 0, {}
    return link_to_diag(L)


def is_unknot(n, adj):
    if n == 0:
        return True
    L = diag_to_link(n, adj)
    if len(L.link_components) != 1:
        return False
    G = L.exterior().fundamental_group()
    return G.num_generators() == 1 and G.num_relators() == 0


def all_moves(n, adj, signs=(+1, -1), m=4):
    for f in faces(n, adj):
        L = len(f)
        for a in range(L):
            for b in range(a + 1, L):
                for s in signs:
                    r = insert_twist(n, adj, f[a], f[b], s, m)
                    if r is not None:
                        yield (f[a], f[b], s), r
