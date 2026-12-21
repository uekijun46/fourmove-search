"""Conway-algebraic (2-algebraic) diagrams.

The 4-valent plane graph of a diagram (n, adj) is reduced by two operations:
  merge: two distinct vertices u, v joined by two edges that are consecutive at u and at v are replaced by one
         vertex (a tangle sum of the two 4-ended tangles they represent);
  loop:  at a vertex, two consecutive ports joined to each other are removed (closing two adjacent ends of a tangle);
         a vertex of degree 2 is removed and its two edges are joined (a connected summand); a vertex of degree 0 is
         removed.
Every vertex always represents a 4-ended (or 2-ended) tangle built from crossings by tangle sums and rotations, i.e.
an algebraic tangle in Conway's sense.  If the graph reduces to nothing, the diagram is a connected sum of numerator
closures of algebraic tangles, so the link is 2-algebraic.  core(n, adj) is the number of vertices left (0 for an
algebraic diagram); it does not depend on the order of the reductions only up to the usual confluence, so it is used
as a heuristic, while algebraic() returns a witness (the list of merges) that can be replayed.
"""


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
