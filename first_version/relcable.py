"""Relative 4-move search for 2-cables of twist knots.

Let T_n be the twist knot with n half twists (T_{-1} = unknot, T_1 = 3_1, T_2 = 4_1, T_3 = 5_2) and c a crossing circle
around its twist region, so that twisting along c by two full twists (-1/2 surgery on c) takes (T_n, c) to (T_{n+4}, c).
Since lk(c, T_n) = 0, the twist preserves the Seifert framing, so it takes C_{2,q}(T_n) to C_{2,q}(T_{n+4}).

Lambda = C_{2,q}(T_{-1}) u c u m, where m is a small meridian of c (a marker that tells the components apart:
K is the component with linking number 0 with both others).  We look for 4-moves between two edges of K (never c or m)
that turn Lambda into a link K' u c' u m' in which c' (after deleting m') is a simple closed curve of the diagram whose
crossings with K' form one block of overcrossings and one block of undercrossings along c', the smaller block having
at most 2 crossings.  Then c' bounds a disk meeting K' in at most 2 points.

Why this suffices: the twist tau along c is a homeomorphism of S^3 - c that is defined on the complement of a
neighbourhood of c; it carries a 4-move in a ball disjoint from c to a 4-move.  So a chain Lambda -> ... -> Lambda'
of 4-moves on K gives a chain tau(K) = C_{2,q}(T_3) -> ... -> tau'(K').  As c' bounds a disk meeting K' in at most 2
points, tau'(K') is K' with four half twists inserted between two strands (or K' itself), i.e. one 4-move away from
K', and K' is 4-move equivalent to K = C_{2,q}(T_{-1}) = T(2,q), which is 4-move trivial.
"""
import sys, warnings
warnings.filterwarnings('ignore')
import spherogram
from fm import link_to_diag, diag_to_link, faces, insert_twist, simplify, ok_planar
from dbl import double_diagram


# ------------------------------------------------------------------ components
def strands(n, adj):
    """Component index of every dart: comp[(c, i)]; components are traced through slots i, i+2."""
    comp = {}
    k = 0
    for c in range(n):
        for i in range(4):
            if (c, i) in comp:
                continue
            d = (c, i)
            while d not in comp:
                comp[d] = k
                o = (d[0], (d[1] + 2) % 4)
                comp[o] = k
                d = adj[o]
            k += 1
    return comp, k


def linking(n, adj, comp, k):
    """Linking numbers between components (orientation: along slot i -> i+2 as traced in strands())."""
    # orientation of each strand at each crossing: entering slot
    enter = {}
    seen = set()
    for c in range(n):
        for i in range(4):
            if (c, i) in seen:
                continue
            d = (c, i)
            while d not in seen:
                seen.add(d)
                o = (d[0], (d[1] + 2) % 4)
                seen.add(o)
                enter[(d[0], d[1] % 2)] = d[1]
                d = adj[o]
    L = [[0] * k for _ in range(k)]
    for c in range(n):
        a, b = comp[(c, 0)], comp[(c, 1)]
        if a == b:
            continue
        uin = enter[(c, 0)]
        oin = enter[(c, 1)]
        pos = (uin == 0 and oin == 3) or (uin == 2 and oin == 1)
        s = 1 if pos else -1
        L[a][b] += s; L[b][a] += s
    return [[x // 2 for x in row] for row in L]


def delete_component(n, adj, comp, x):
    """Remove component x (or a set of components); return (n', adj') with crossings renumbered."""
    xs = set(x) if isinstance(x, (set, list, tuple)) else {x}
    adj = dict(adj)
    dead = set()
    for c in range(n):
        if comp[(c, 0)] in xs or comp[(c, 1)] in xs:
            dead.add(c)
    # join the kept strand through each dead crossing
    for c in sorted(dead):
        for i in (0, 1):
            if comp[(c, i)] in xs:
                continue
            p, q = adj[(c, i)], adj[(c, i + 2)]
            if p == (c, i + 2):        # a loop: the strand closes up through this crossing only
                continue
            adj[p] = q; adj[q] = p
    keep = [c for c in range(n) if c not in dead]
    idx = {c: j for j, c in enumerate(keep)}
    new = {}
    for (c, i), (d, j) in adj.items():
        if c in idx and d in idx:
            new[(idx[c], i)] = (idx[d], j)
    delete_component.idx = idx
    return len(keep), new


# ------------------------------------------------------------------ crossing circles
def crossing_circle(n, adj, dj, dk):
    """Insert a circle c around the edges of darts dj, dk (which lie on a common face F), crossing them in the
    pattern over (e1), over (e2), under (e2), under (e1) along c.  Returns (n+4, adj', crossings of c)."""
    a1, b1 = dj, adj[dj]
    a2, b2 = dk, adj[dk]
    X1, X4, X2, X3 = n, n + 1, n + 2, n + 3
    new = dict(adj)
    for d in (a1, b1, a2, b2):
        new.pop(d, None)

    def link(p, q):
        new[p] = q; new[q] = p
    # e1: a1 -> X1 (c over; K under 0 -> 2) -> X4 (c under; K over 3 -> 1) -> b1
    link(a1, (X1, 0)); link((X1, 2), (X4, 3)); link((X4, 1), b1)
    # e2: a2 -> X2 (c under; K over 3 -> 1) -> X3 (c over; K under 0 -> 2) -> b2
    link(a2, (X2, 3)); link((X2, 1), (X3, 0)); link((X3, 2), b2)
    # c: X1(F side 1) - X3(F side 1); X3(out 3) - X2(out 2); X2(F 0) - X4(F 0); X4(out 2) - X1(out 3)
    link((X1, 1), (X3, 1)); link((X3, 3), (X2, 2)); link((X2, 0), (X4, 0)); link((X4, 2), (X1, 3))
    return n + 4, new


def meridian(n, adj, d):
    """A small circle m around the single edge of dart d (Hopf clasp with that strand)."""
    a, b = d, adj[d]
    Y1, Y2 = n, n + 1
    new = dict(adj)
    new.pop(a, None); new.pop(b, None)

    def link(p, q):
        new[p] = q; new[q] = p
    link(a, (Y1, 0)); link((Y1, 2), (Y2, 3)); link((Y2, 1), b)
    # m: Y1 slot 1 (right of the edge) - Y2 slot 0 (right); Y1 slot 3 (left) - Y2 slot 2 (left)
    link((Y1, 1), (Y2, 0)); link((Y1, 3), (Y2, 2))
    return n + 2, new


def twist_region(n, adj):
    """Longest chain of bigons: list of crossings."""
    par = list(range(n))

    def f(x):
        while par[x] != x:
            par[x] = par[par[x]]; x = par[x]
        return x
    for fc in faces(n, adj):
        if len(fc) == 2 and fc[0][0] != fc[1][0]:
            par[f(fc[0][0])] = f(fc[1][0])
    groups = {}
    for x in range(n):
        groups.setdefault(f(x), []).append(x)
    return max(groups.values(), key=len)


def writhe_of(n, adj, comp, x):
    """Writhe of the self-crossings of component x."""
    L = diag_to_link(n, adj)
    s = 0
    for c in range(n):
        if comp[(c, 0)] == x and comp[(c, 1)] == x:
            s += L.crossings[c].sign
    return s


def knot_type(D):
    if D[0] == 0:
        return 'unknot'
    try:
        return [str(x) for x in diag_to_link(*D).exterior().identify()]
    except Exception:
        return '?'


# ------------------------------------------------------------------ Lambda
def build_lambda(q, base='L5a1', cid=1):
    """Diagram of C_{2,q}(U) u c u m for the 2-component link base = U u c (c = our component cid, U the other).
    The framing q is measured against the Seifert framing of U (blackboard framing = writhe of U's self-crossings)."""
    from cablelib import twist_sign
    W = link_to_diag(spherogram.Link(base))
    comp, k = strands(*W)
    uid = 1 - cid
    d = next(dd for dd in sorted(W[1]) if comp[dd] == cid)
    n, adj = meridian(*W, d)
    comp, k = strands(n, adj)
    wU = writhe_of(n, adj, comp, uid)
    m2, a2 = double_diagram(n, adj)
    lane = double_diagram.lane_dart
    # framing twists between the two lanes of an edge of U
    eu = next(dd for dd in sorted(adj) if comp[dd] == uid)
    d0, d1 = lane(eu[0], eu[1], 0), lane(eu[0], eu[1], 1)
    e0, e1 = {d0, a2[d0]}, {d1, a2[d1]}
    f = next(f for f in faces(m2, a2) if any(x in e0 for x in f) and any(x in e1 for x in f))
    x0 = next(x for x in f if x in e0); x1 = next(x for x in f if x in e1)
    kt = q - 2 * wU
    D = (m2, a2)
    comp2, _ = strands(*D)
    orig = {}
    for dd in adj:
        for l in (0, 1):
            orig[comp2[lane(dd[0], dd[1], l)]] = comp[dd]
    twins = {}
    for x, o in orig.items():
        twins.setdefault(o, []).append(x)
    mid = [o for o in twins if o not in (cid, uid)][0]
    # mark one dart of each component to delete (survives renumbering of other crossings? use a crossing-free marker:
    # delete one at a time, re-identifying by the darts of the original doubled diagram)
    dead_darts = []
    for o in (cid, mid):
        x = max(twins[o])
        dead_darts.append(next(dd for dd in sorted(D[1]) if comp2[dd] == x))
    if kt != 0:
        s = twist_sign() * (1 if kt > 0 else -1)
        D = insert_twist(*D, x0, x1, s, abs(kt))
    # delete the two twins (the inserted twist crossings have higher numbers, so the marker darts are unchanged)
    cmpD, _ = strands(*D)
    xs = [cmpD[dd] for dd in dead_darts]
    keep_c = next(dd for dd in sorted(D[1]) if orig.get(comp2.get(dd, -1), None) == cid and cmpD[dd] not in xs)
    keep_m = next(dd for dd in sorted(D[1]) if orig.get(comp2.get(dd, -1), None) == mid and cmpD[dd] not in xs)
    for x in sorted(xs, reverse=True):
        cmpD, _ = strands(*D)
        D = delete_component(*D, cmpD, x)
        # keep_c, keep_m darts may be renumbered: recompute by component structure below
    return D, wU


def roles(n, adj):
    """(K, c, m) component indices: K has linking number 0 with both others, c and m are Hopf linked;
    c is the one of c, m with more crossings with K (m is a small meridian of c)."""
    cmp, k = strands(n, adj)
    if k != 3:
        return None
    Lk = linking(n, adj, cmp, k)
    K = [i for i in range(3) if all(Lk[i][j] == 0 for j in range(3))]
    if len(K) != 1:
        return None
    K = K[0]
    o = [i for i in range(3) if i != K]
    cnt = {i: sum(1 for c in range(n) if {cmp[(c, 0)], cmp[(c, 1)]} == {i, K}) for i in o}
    c = max(o, key=lambda i: cnt[i])
    m = min(o, key=lambda i: cnt[i])
    if cnt[c] == cnt[m]:
        return None
    return cmp, K, c, m


# ------------------------------------------------------------------ disks bounded by c
def disk_bound(n, adj, cmp, K, c):
    """Upper bound for the number of points in which a disk bounded by c meets K, from the diagram (other
    components must have been deleted).  c must have no self-crossings.  The disk is a 'terraced' graph over one of
    the two sides R of c in S^2: high where c is over K, low where c is under K, with cliffs (arcs in R between the
    switch points of the over/under pattern of c) along which the disk is vertical; K meets the disk once for every
    edge of K that a cliff crosses.  Returns None if c has self-crossings."""
    import heapq
    # trace c: list of (crossing, entering slot)
    start = next(d for d in sorted(adj) if cmp[d] == c)
    trace = []
    d = start
    while True:
        cr, i = d
        if cmp[(cr, (i + 1) % 4)] == c:
            return None
        trace.append((cr, i))
        d = adj[(cr, (i + 2) % 4)]
        if d == start:
            break
    pat = ['U' if i % 2 == 0 else 'O' for cr, i in trace]
    L = len(trace)
    if L == 0:
        return 0
    sw = [j for j in range(L) if pat[j] != pat[j - 1]]          # switch on the c-edge entering trace[j]
    if not sw:
        return 0
    # faces and their adjacency across K-edges
    F = faces(n, adj)
    fid = {}
    for k, f in enumerate(F):
        for x in f:
            fid[x] = k
    # face on the right of the edge leaving dart x is fid[x]; the left face of edge x->adj[x] is the face of adj[x]
    # c-edges: leaving dart of trace j is (cr, i+2) -> adj = trace[j+1] dart
    cdarts = set()
    for (cr, i) in trace:
        cdarts.add((cr, i)); cdarts.add((cr, (i + 2) % 4))
    # graph of faces: neighbours across K-edges (not c-edges), weight 1
    nb = {k: set() for k in range(len(F))}
    for x, y in adj.items():
        if x in cdarts or y in cdarts:
            continue
        a, b = fid[x], fid[y]
        if a != b:
            nb[a].add(b); nb[b].add(a)
    # the two sides of c: faces right/left of the c-edges, flooded without crossing c-edges (but crossing K edges)
    def side(seed_faces):
        S = set(seed_faces); st = list(S)
        while st:
            a = st.pop()
            for b in nb[a]:
                if b not in S:
                    S.add(b); st.append(b)
        return S
    right = [fid[(cr, (i + 2) % 4)] for (cr, i) in trace]        # face right of c-edge j (leaving trace j)
    left = [fid[adj[(cr, (i + 2) % 4)]] for (cr, i) in trace]
    best = None
    for gates in (right, left):
        S = side(gates)
        # switch j lies on the c-edge entering trace[j] = edge leaving trace[j-1]
        g = [gates[(j - 1) % L] for j in sw]

        def dist(a, b):
            D = {a: 0}; pq = [(0, a)]
            while pq:
                dd, u = heapq.heappop(pq)
                if u == b:
                    return dd
                if dd > D[u]:
                    continue
                for v in nb[u]:
                    if v in S and dd + 1 < D.get(v, 1e9):
                        D[v] = dd + 1; heapq.heappush(pq, (dd + 1, v))
            return 10 ** 6
        m = len(g)
        C = [[dist(g[i], g[j]) if i != j else 0 for j in range(m)] for i in range(m)]
        # min-cost non-crossing perfect matching on the cyclic sequence (interval DP)
        from functools import lru_cache

        @lru_cache(None)
        def M(i, j):
            if i > j:
                return 0
            best_ = 10 ** 6
            for k in range(i + 1, j + 1, 2):
                best_ = min(best_, C[i][k] + M(i + 1, k - 1) + M(k + 1, j))
            return best_
        v = M(0, m - 1)
        best = v if best is None else min(best, v)
    return best
