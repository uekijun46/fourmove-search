import pickle, json
from fm import *
tag, start, chain, final, hit = pickle.load(open('ktarget_fig8dc_7.pkl', 'rb'))
_, _, path2 = pickle.load(open('path_kK12n714_1.pkl', 'rb'))
def enc(n, adj):
    return {"n": n, "adj": [[c, i, d, j] for (c, i), (d, j) in sorted(adj.items())]}
steps = [{"D": enc(*D), "PD": [list(x) for x in diag_to_link(*D).PD_code()],
          "move": [list(mv[0]), list(mv[1]), mv[2]]} for D, mv in list(chain) + list(path2)]
json.dump({"knot": "(2,-1)-cable of the figure-eight knot (mirror of the (2,1)-cable; 17 crossings)",
           "start": enc(*start), "intermediate": "K12n714 after move 21",
           "steps": steps}, open('cert_fig8_2cable.json', 'w'))
print(len(steps), 'moves written')
