import sys, pickle
from fm import *
from vlib import same, ext
tag, start, chain, final, hit = pickle.load(open(sys.argv[1], 'rb'))
print(tag, 'start', start[0], 'moves', len(chain), 'target', hit)
cur_ok = same(ext(*start), ext(*chain[0][0])) if chain else 'n/a'
print('start ~ D0:', cur_ok)
for i, (D, mv) in enumerate(chain):
    m, a = insert_twist(*D, mv[0], mv[1], mv[2], 4)
    assert ok_planar(m, a) and len(diag_to_link(m, a).link_components) == 1
    nxt = chain[i + 1][0] if i + 1 < len(chain) else final
    print(f'step {i+1}: {D[0]} -> {m} ~ next ({nxt[0]}):', same(diag_to_link(m, a).exterior(), ext(*nxt)))
M = ext(*final)
print('final identify:', M.identify())
