"""Replay and independently check a saved 4-move path.
path = [((n, adj), move), ...]; step i applies `move` to the stored diagram D_i.
Checks: (1) D_0 is the start diagram up to isotopy (same exterior),
(2) for each i, insert(D_i, move) is isotopic to D_{i+1} (exterior check:
isometry if hyperbolic, else homology of cyclic covers), (3) the last step
gives the unknot (pi_1 = Z).
"""
import sys, pickle
from fm import *
import snappy


def ext(n, adj):
    return diag_to_link(n, adj).exterior()


def same(M, N):
    try:
        if M.volume() > 0.5 and abs(M.volume() - N.volume()) < 1e-6:
            if M.solution_type() == 'all tetrahedra positively oriented' and \
               N.solution_type() == 'all tetrahedra positively oriented':
                return 'isometric' if M.is_isometric_to(N) else 'DIFFERENT'
    except Exception:
        pass
    inv = []
    for k in (2, 3, 4, 5):
        a = [str(C.homology()) for C in M.covers(k, cover_type='cyclic')]
        b = [str(C.homology()) for C in N.covers(k, cover_type='cyclic')]
        inv.append(sorted(a) == sorted(b))
    return 'covers agree' if all(inv) else 'DIFFERENT'


name, start, path = pickle.load(open(sys.argv[1], 'rb'))
print(name, 'start crossings', start[0], 'steps', len(path))
print('D0 vs start:', same(ext(*start), ext(*path[0][0])))
for i, (D, mv) in enumerate(path):
    m, a = insert_twist(*D, mv[0], mv[1], mv[2], 4)
    assert ok_planar(m, a)
    L = diag_to_link(m, a)
    assert len(L.link_components) == 1
    if i + 1 < len(path):
        nxt = path[i + 1][0]
        print(f'step {i+1}: {D[0]} -> +4 twist -> {m} crossings; ~ next ({nxt[0]}):', same(L.exterior(), ext(*nxt)))
    else:
        k, b = simplify(m, a)
        print(f'step {i+1}: {D[0]} -> {m}; simplified {k}; unknot:', is_unknot(m, a))
