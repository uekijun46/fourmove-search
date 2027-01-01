"""Conway-algebraic diagrams via the Tait graph.

A link diagram is algebraic in Conway's sense (built from the basic polyhedron 1* by substituting algebraic
tangles) exactly when its Tait (checkerboard) graph has no K_4 minor, i.e. is series-parallel; the planar dual of a
series-parallel graph is series-parallel, so either colour class may be used.  Przytycki proved the 4-move
conjecture for 2-algebraic (= Conway algebraic) links, so such a diagram is a target of the search.

tait_core(n, adj): number of vertices left after deleting loops, parallel edges, vertices of degree <= 1 and
suppressing vertices of degree 2 (0 iff series-parallel).
"""
import networkx as nx
from fm import faces


def tait_graph(n, adj):
    F = faces(n, adj)
    fid = {}
    for k, f in enumerate(F):
        for d in f:
            fid[d] = k                       # dart (c, j) = corner between slots j-1 and j of crossing c
    col = {}
    nbr = {k: [] for k in range(len(F))}
    for c in range(n):
        for j in range(4):
            a, b = fid[(c, j)], fid[(c, (j + 1) % 4)]
            nbr[a].append(b); nbr[b].append(a)
    for s in range(len(F)):
        if s in col:
            continue
        col[s] = 0
        st = [s]
        while st:
            x = st.pop()
            for y in nbr[x]:
                if y not in col:
                    col[y] = 1 - col[x]; st.append(y)
                elif col[y] == col[x]:
                    raise ValueError('faces not 2-colourable')
    G = nx.MultiGraph()
    G.add_nodes_from(k for k in col if col[k] == 0)
    for c in range(n):
        j = 0 if col[fid[(c, 0)]] == 0 else 1
        G.add_edge(fid[(c, j)], fid[(c, j + 2)], crossing=c)
    return G


def sp_core(G):
    H = nx.Graph()
    H.add_nodes_from(G.nodes())
    H.add_edges_from((u, v) for u, v in G.edges() if u != v)
    changed = True
    while changed:
        changed = False
        for v in list(H.nodes()):
            if v not in H:
                continue
            d = H.degree(v)
            if d <= 1:
                H.remove_node(v); changed = True
            elif d == 2:
                a, b = list(H.neighbors(v))
                H.remove_node(v); H.add_edge(a, b); changed = True
    return H.number_of_nodes()


def tait_core(n, adj):
    if n == 0:
        return 0
    return sp_core(tait_graph(n, adj))


def is_algebraic_diagram(n, adj):
    return tait_core(n, adj) == 0

# ----------------------------------------------------------------------------------------------------
# Second implementation (used by mitm.py): reduction of the 4-valent diagram graph itself.
# The two implementations were written in separate search sessions; their function names are disjoint.
# ----------------------------------------------------------------------------------------------------
# Conway-algebraic (2-algebraic) diagrams.
# 
# The 4-valent plane graph of a diagram (n, adj) is reduced by two operations:
#   merge: two distinct vertices u, v joined by two edges that are consecutive at u and at v are replaced by one
#          vertex (a tangle sum of the two 4-ended tangles they represent);
#   loop:  at a vertex, two consecutive ports joined to each other are removed (closing two adjacent ends of a tangle);
#          a vertex of degree 2 is removed and its two edges are joined (a connected summand); a vertex of degree 0 is
#          removed.
# Every vertex always represents a 4-ended (or 2-ended) tangle built from crossings by tangle sums and rotations, i.e.
# an algebraic tangle in Conway's sense.  If the graph reduces to nothing, the diagram is a connected sum of numerator
# closures of algebraic tangles, so the link is 2-algebraic.  core(n, adj) is the number of vertices left (0 for an
# algebraic diagram); it does not depend on the order of the reductions only up to the usual confluence, so it is used
# as a heuristic, while algebraic() returns a witness (the list of merges) that can be replayed.



def graph(n, adj):
    ports = {c: [(c, i) for i in range(4)] for c in range(n)}
    partner = dict(adj)
    owner = {(c, i): c for c in range(n) for i in range(4)}
    return ports, partner, owner


def reduce(n, adj, record=None):
    ports, partner, owner = graph(n, adj)
    changed = True
    while changed:
        changed = False
        for u in list(ports):
            if u not in ports:
                continue
            P = ports[u]
            # loops at u
            k = len(P)
            done = False
            for a in range(k):
                p, q = P[a], P[(a + 1) % k]
                if k >= 2 and partner[p] == q:
                    if k == 2:
                        del ports[u]
                    else:
                        ports[u] = [x for x in P if x not in (p, q)]
                    if record is not None:
                        record.append(('loop', u))
                    changed = done = True
                    break
            if done:
                continue
            if k == 2:                    # remove a 2-ended vertex, join its edges
                p, q = P
                x, y = partner[p], partner[q]
                partner[x] = y; partner[y] = x
                del ports[u]
                if record is not None:
                    record.append(('sum', u))
                changed = True
                continue
            if k == 0:
                del ports[u]
                changed = True
                continue
            # merge with a neighbour along two consecutive edges
            for a in range(k):
                p, q = P[a], P[(a + 1) % k]
                pp, qq = partner[p], partner[q]
                v = owner[pp]
                if v == u or owner[qq] != v:
                    continue
                Q = ports[v]
                m = len(Q)
                j = Q.index(qq)
                if Q[(j + 1) % m] != pp:
                    continue
                # u ports after q ... before p ; v ports after pp ... before qq
                rest_u = [P[(a + 2 + t) % k] for t in range(k - 2)]
                jp = Q.index(pp)
                rest_v = [Q[(jp + 1 + t) % m] for t in range(m - 2)]
                newP = rest_u + rest_v
                for x in rest_v:
                    owner[x] = u
                ports[u] = newP
                del ports[v]
                if record is not None:
                    record.append(('merge', u, v))
                changed = True
                break
    return ports


def core(n, adj):
    if n == 0:
        return 0
    return len(reduce(n, adj))


def algebraic(n, adj):
    rec = []
    left = reduce(n, adj, rec)
    return (len(left) == 0), rec


if __name__ == '__main__':
    import warnings; warnings.filterwarnings('ignore')
    import spherogram
    from fm import link_to_diag
    for nm in ['3_1', '4_1', '5_2', '7_4', '8_5', '8_18', '9_40', '8_16', '10_123', '9_46', 'L6a4', '12a_1']:
        try:
            D = link_to_diag(spherogram.Link(nm))
        except Exception:
            continue
        print(nm, D[0], 'core', core(*D))
    from cablelib import cable_diagram
    for K in ['3_1', '4_1', '5_2']:
        D = cable_diagram(K, 1)
        print('C(', K, ')', D[0], 'core', core(*D))
