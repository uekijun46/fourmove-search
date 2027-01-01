"""Number of Seifert circles of a knot diagram (n, adj) (slots counterclockwise, strand 0-2 under).
A diagram with s Seifert circles is isotopic to a closed s-braid (Yamada), so s <= 3 certifies a closed 3-braid."""


def entering(n, adj):
    """enter[(c, k)] = slot through which strand k (0: under 0-2, 1: over 1-3) enters crossing c, along one
    traversal of each component."""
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
    return enter


def seifert_circles(n, adj):
    if n == 0:
        return 1
    enter = entering(n, adj)
    ins = {}
    for c in range(n):
        e0, e1 = enter[(c, 0)], enter[(c, 1)]
        ins[(c, e0)] = (e1 + 2) % 4        # oriented smoothing: from one entering slot to the other strand's exit
        ins[(c, e1)] = (e0 + 2) % 4
    seen = set()
    cnt = 0
    for st in ins:
        if st in seen:
            continue
        cnt += 1
        x = st
        while x not in seen:
            seen.add(x)
            c, e = x
            out = ins[x]
            x = adj[(c, out)]
    return cnt


if __name__ == '__main__':
    import warnings; warnings.filterwarnings('ignore')
    import spherogram
    from fm import link_to_diag
    for nm in ['3_1', '4_1', '5_2', '8_19', '10_124', '7_4']:
        D = link_to_diag(spherogram.Link(nm))
        print(nm, seifert_circles(*D))
    L = spherogram.Link(braid_closure=[1, 1, 2, -1, 2, 3, -2, 3])
    print('4-braid closure', seifert_circles(*link_to_diag(L)))
    from mitm import cable_start
    print('C(5_2)', seifert_circles(*cable_start('5_2', 1)[0]))
