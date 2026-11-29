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
