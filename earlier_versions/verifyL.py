import sys, pickle
from fm import *
import snappy
from vlib import same, ext
name, start, path = pickle.load(open(sys.argv[1], 'rb'))
print(name, 'start crossings', start[0], 'steps', len(path))
L0=diag_to_link(*start); print('start: comps',len(L0.link_components),'lk',L0.linking_matrix())
print('D0 vs start:', same(ext(*start), ext(*path[0][0])))
for i, (D, mv) in enumerate(path):
    m, a = insert_twist(*D, mv[0], mv[1], mv[2], 4)
    assert ok_planar(m, a)
    L = diag_to_link(m, a)
    assert len(L.link_components) == 2
    if i + 1 < len(path):
        nxt = path[i + 1][0]
        print(f'step {i+1}: {D[0]} -> {m}; ~ next ({nxt[0]}):', same(L.exterior(), ext(*nxt)), ' lk', L.linking_matrix()[0][1])
    else:
        k, b = simplify(m, a)
        F = diag_to_link(k, b)
        G = F.exterior().fundamental_group()
        print(f'step {i+1}: {D[0]} -> {m}; simplified {k} crossings, comps {len(F.link_components)}, lk {F.linking_matrix()}, pi1 gens {G.num_generators()} rels {G.relators()}')
