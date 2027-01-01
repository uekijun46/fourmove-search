"""Layouts of D_1..D_27 for the figures of the paper: (P, z, intervals of the two edges of the move)."""
import json, pickle, sys, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
import numpy as np
C = json.load(open('cert_fig8_2cable.json')); S = C['steps']
def dec(e): return e["n"], {(c, i): (d, j) for c, i, d, j in e["adj"]}
def one(k):
    import anim_build2 as A
    from relax2 import relax2
    from geom import extract
    from record import isomorphism
    from fourmove import edge_interval
    n, adj = dec(S[k]['D']); d1, d2, s = S[k]['move']; sn = (n, adj, list(range(n)))
    P0, z0 = A.geom_from(sn)
    st_, (P0, z0) = relax2(P0, z0, steps=520, sp=A.SP, tension=0.3)
    ex = extract(P0, z0)
    g = isomorphism((n, adj), (ex['n'], ex['adj'])); assert g is not None
    ivs = [edge_interval(ex, g(tuple(d))) for d in (d1, d2)]
    print('geom', k + 1, flush=True)
    return (P0, z0, ivs)
if __name__ == '__main__':
    with Pool(2) as p:
        out = p.map(one, range(27), chunksize=1)
    pickle.dump(out, open('paper_geoms.pkl', 'wb')); print('done')
