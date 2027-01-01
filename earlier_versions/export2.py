import sys, pickle, json
from fm import *
tag, start, chain, final, hit = pickle.load(open(sys.argv[1], 'rb'))
_, _, path2 = pickle.load(open(sys.argv[2], 'rb'))
steps = []
for D, mv in list(chain) + list(path2):
    L = diag_to_link(*D)
    steps.append({"crossings": D[0], "PD": [list(x) for x in L.PD_code()],
                  "move": {"dart1": list(mv[0]), "dart2": list(mv[1]), "sign": mv[2]}})
json.dump({"knot": sys.argv[3], "convention": "Step i: apply one 4-move (insert 4 half twists of the given sign between the edges starting at dart1, dart2, which share a face) to D_i; the result is isotopic to D_{i+1}. After the last move the diagram simplifies to the unknot.",
           "intermediate_known_knot": hit, "steps": steps}, open(sys.argv[4], 'w'), indent=1)
print('wrote', sys.argv[4], len(steps), 'moves')
