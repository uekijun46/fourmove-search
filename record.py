"""Recorded simplification: every elementary move is logged with a snapshot.

A snapshot is (n, adj, labels): slot adjacency as in fm.py, plus crossing labels.
Elementary moves recorded:
  R1   remove a kink                     (highlight: the kink crossing)
  R2   remove a bigon                    (highlight: the two crossings)
  R3   slide a strand across a triangle  (highlight: the three crossings)
  PU   pick up an over-arc (or under-arc) and lay it down along another path
       that stays over (under) everything (highlight: the old arc's crossings;
       the next frame highlights the new arc's crossings)
"""
import random, collections
import warnings
warnings.filterwarnings("ignore")
import networkx as nx
import spherogram
from spherogram import Crossing, Link
from spherogram.links import simplify as S
from spherogram.links.links_base import CrossingStrand, CrossingEntryPoint


# ---------- conversions -------------------------------------------------------
def link_from(n, adj, labels):
    X = [Crossing(labels[k]) for k in range(n)]
    done = set()
    for (c, i), (d, j) in adj.items():
        if (c, i) in done:
            continue
        X[c][i] = X[d][j]
        done.add((c, i)); done.add((d, j))
    return Link(X)


def snap(L):
    idx = {c: k for k, c in enumerate(L.crossings)}
    adj = {}
    for c in L.crossings:
        for i in range(4):
            d, j = c.adjacent[i]
            adj[(idx[c], i)] = (idx[d], j)
    return len(L.crossings), adj, [c.label for c in L.crossings]


# ---------- canonical form / isomorphism -------------------------------------
def _bfs_code(n, adj, s, r):
    num = {s: 0}; rot = {s: r}; order = [s]; code = []
    k = 0
    while k < len(order):
        c = order[k]; k += 1
        for t in range(4):
            d, j = adj[(c, (rot[c] + t) % 4)]
            if d not in num:
                num[d] = len(order); order.append(d); rot[d] = j - (j % 2)
            code.append((num[d], (j - rot[d]) % 4))
    return tuple(code), order, rot


def canon(n, adj):
    if n == 0:
        return ()
    return min(_bfs_code(n, adj, s, r)[0] for s in range(n) for r in (0, 2))


def isomorphism(A, B):
    """dart map from diagram A=(n,adj) to B, or None (orientation-preserving on S^2)."""
    (na, aa), (nb, ab) = A[:2], B[:2]
    if na != nb:
        return None
    ca, oa, ra = _bfs_code(na, aa, 0, 0)
    for s in range(nb):
        for r in (0, 2):
            cb, ob, rb = _bfs_code(nb, ab, s, r)
            if cb == ca:
                cmap = dict(zip(oa, ob))
                return lambda d, cmap=cmap, ra=ra, rb=rb: (cmap[d[0]], (d[1] - ra[d[0]] + rb[cmap[d[0]]]) % 4)
    return None


# ---------- elementary moves --------------------------------------------------
def try_R12(L):
    before = snap(L)
    for C in list(L.crossings):
        elim, changed = S.reidemeister_I_and_II(L, C)
        if elim:
            return before, ('R1' if len(elim) == 1 else 'R2', sorted(c.label for c in elim))
    return None


def _pickup_gain(L, G, kind, strand):
    startcep = strand[0].previous()
    if startcep == strand[-1]:
        return None
    if startcep == strand[-1].next() and startcep.other() in strand:
        return None
    crossing_set = {cep.crossing for cep in strand}
    endpoint = strand[-1].next()
    if endpoint.crossing in crossing_set or startcep.crossing in crossing_set:
        return None
    if len(crossing_set) != len(strand):
        return None
    edges_crossed = S.dual_edges(strand, G)
    source, dest = edges_crossed[0][0], edges_crossed[-1][0]
    nx.set_edge_attributes(G, 1, 'weight')
    for (f0, f1) in edges_crossed:
        G[f0][f1]['weight'] = 0
    path = nx.shortest_path(G, source, dest, weight='weight')
    new_len = sum(G[f0][f1]['weight'] for f0, f1 in zip(path, path[1:]))
    return len(crossing_set) - new_len


def _do_pickup(L, G, kind, strand, fresh):
    """pickup_strand from spherogram without the trailing R1/R2 reductions."""
    startcep = strand[0].previous()
    crossing_set = {cep.crossing for cep in strand}
    endpoint = strand[-1].next()
    edges_crossed = S.dual_edges(strand, G)
    source, dest = edges_crossed[0][0], edges_crossed[-1][0]
    nx.set_edge_attributes(G, 1, 'weight')
    for (f0, f1) in edges_crossed:
        G[f0][f1]['weight'] = 0
    path = nx.shortest_path(G, source, dest, weight='weight')
    S.remove_strand(L, strand)
    loose_end = startcep.rotate(2)
    newcrossings = []
    for i in range(len(path) - 1):
        f1, f2 = path[i:i + 2]
        if G[f1][f2]['weight'] > 0:
            cep_to_cross = G[f1][f2]['interface'][f1]
            lab = fresh()
            new_crossing, loose_end = S.cross(L, cep_to_cross, kind, loose_end, lab)
            newcrossings.append(new_crossing)
    ec, ecep = endpoint.crossing, endpoint.strand_index
    ec[ecep] = loose_end
    L.crossings.extend(newcrossings)
    S.basic_simplify(L, force_build_components=True, to_visit=set())
    return [c.label for c in newcrossings]


def best_pickup(L):
    best = None
    for kind in ('over', 'under'):
        for strand in S.over_or_under_strands(L, kind):
            if len(strand) <= 1:
                continue
            G = S.dual_graph_as_nx(L)
            g = _pickup_gain(L, G, kind, strand)
            if g and g > 0 and (best is None or g > best[0]):
                best = (g, kind, [ (cep.crossing.label, cep.strand_index) for cep in strand ])
    return best


def apply_pickup(L, kind, strand_spec, fresh):
    bylab = {c.label: c for c in L.crossings}
    strand = [CrossingEntryPoint(bylab[l], i) for l, i in strand_spec]
    G = S.dual_graph_as_nx(L)
    return _do_pickup(L, G, kind, strand, fresh)


def r3_moves(L):
    out = []
    for face in S.possible_type_III_moves(L):
        out.append([(ce.crossing.label, ce.strand_index) for ce in face])
    return out


def apply_r3(L, spec):
    bylab = {c.label: c for c in L.crossings}
    triple = [CrossingStrand(bylab[l], i) for l, i in spec]
    S.reidemeister_III(L, triple)
    L._rebuild(True)


def reducible(L):
    if S.has_reidemeister_I_or_II(L):
        return True
    return best_pickup(L) is not None


def bfs_r3(L, max_depth=6, max_states=3000):
    """shortest sequence of R3 moves after which an R1/R2 or a reducing pickup exists."""
    start = L.copy()
    seen = {canon(*snap(start)[:2])}
    frontier = [(start, [])]
    for depth in range(max_depth):
        nxt = []
        for M, path in frontier:
            for spec in r3_moves(M):
                N = M.copy()
                try:
                    apply_r3(N, spec)
                except Exception:
                    continue
                key = canon(*snap(N)[:2])
                if key in seen:
                    continue
                seen.add(key)
                if reducible(N):
                    return path + [spec]
                nxt.append((N, path + [spec]))
                if len(seen) > max_states:
                    return None
        frontier = nxt
        if not frontier:
            return None
    return None


def recorded_simplify(L, fresh, log=None):
    """Simplify L in place; return list of frames (snapshot_before, (type, highlight, extra))."""
    frames = []
    while True:
        r = try_R12(L)
        if r:
            frames.append((r[0], (r[1][0], r[1][1], None)))
            continue
        p = best_pickup(L)
        if p:
            before = snap(L)
            gain, kind, spec = p
            newlabs = apply_pickup(L, kind, spec, fresh)
            frames.append((before, ('PU-' + kind, sorted({l for l, _ in spec}), newlabs)))
            continue
        path = bfs_r3(L)
        if path:
            for spec in path:
                before = snap(L)
                apply_r3(L, spec)
                frames.append((before, ('R3', sorted({l for l, _ in spec}), None)))
            continue
        break
    return frames


# ---------- connecting two diagrams of the same knot -----------------------------
def flat_pickups(L):
    """over/under arcs that can be rerouted with the same number of crossings."""
    out = []
    for kind in ('over', 'under'):
        for strand in S.over_or_under_strands(L, kind):
            if len(strand) <= 1:
                continue
            G = S.dual_graph_as_nx(L)
            g = _pickup_gain(L, G, kind, strand)
            if g == 0:
                out.append((kind, [(cep.crossing.label, cep.strand_index) for cep in strand]))
    return out


def neighbours(M, fresh, use_pickups):
    for spec in r3_moves(M):
        N = M.copy()
        try:
            apply_r3(N, spec)
        except Exception:
            continue
        yield ('R3', spec), N
    if use_pickups:
        for kind, spec in flat_pickups(M):
            N = M.copy()
            try:
                apply_pickup(N, kind, spec, fresh)
            except Exception:
                continue
            yield ('PU-' + kind, spec), N


def connect(A_link, B_diag, fresh, max_depth=5, max_states=20000, use_pickups=False):
    """Find a sequence of moves taking A_link to a diagram isomorphic to B_diag.
    Bidirectional BFS on canonical forms. Returns list of (move, state_link) along the
    path from A, or None.  Moves on the B side are replayed on the A side by matching."""
    target = canon(*B_diag[:2])
    a0 = canon(*snap(A_link)[:2])
    if a0 == target:
        return []
    B_link = link_from(B_diag[0], B_diag[1], list(range(10000, 10000 + B_diag[0])))
    fa = {a0: (None, None, A_link)}   # canon -> (parent canon, move, link)
    fb = {target: (None, None, B_link)}
    qa, qb = [a0], [target]
    meet = None
    for depth in range(max_depth):
        for side in ('a', 'b'):
            F, Q, O = (fa, qa, fb) if side == 'a' else (fb, qb, fa)
            nq = []
            for key in Q:
                M = F[key][2]
                for mv, N in neighbours(M, fresh, use_pickups):
                    k = canon(*snap(N)[:2])
                    if k in F:
                        continue
                    F[k] = (key, mv, N)
                    nq.append(k)
                    if k in O:
                        meet = k
                        break
                    if len(fa) + len(fb) > max_states:
                        return None
                if meet:
                    break
            if side == 'a':
                qa = nq
            else:
                qb = nq
            if meet:
                break
        if meet:
            break
    if not meet:
        return None
    # forward part: A -> meet
    fwd = []
    k = meet
    while fa[k][0] is not None:
        fwd.append(k); k = fa[k][0]
    fwd.reverse()
    # backward part: meet -> B  (states listed from meet towards B)
    back = []
    k = meet
    while fb[k][0] is not None:
        k = fb[k][0]; back.append(k)
    # replay on the A side: at each step find a move from the current A-side link whose
    # result has the required canonical form
    path = []
    M = A_link.copy()
    for k in fwd + back:
        found = None
        for mv, N in neighbours(M, fresh, use_pickups=True):
            if canon(*snap(N)[:2]) == k:
                found = (mv, N); break
        if found is None:
            return None
        path.append((found[0], snap(M), found[1]))
        M = found[1]
    return path
