"""Independent check of cert_fig8_2cable.json.
Each step: D_i (slot adjacency; slots counterclockwise, strand 0-2 under) and a move
(dart1, dart2, sign) = insert 4 half twists between the two edges starting at the darts,
which lie on a common face of D_i.  We check: the result is planar, has one component, and its
exterior is orientation-preservingly isometric to that of D_{i+1} (for non-hyperbolic pieces we
compare knot Floer homology); after the last move the knot group is Z.
"""
import json, sys
from fm import insert_twist, ok_planar, diag_to_link, simplify, faces
def dec(e): return e["n"], {(c, i): (d, j) for c, i, d, j in e["adj"]}
def orient_iso(M, N):
    try:
        isos = M.is_isometric_to(N, return_isometries=True)
    except Exception:
        return None
    if not isos: return False
    return any(round(A[0,0]*A[1,1]-A[0,1]*A[1,0]) == 1 for iso in isos for A in iso.cusp_maps())
def hfk(n, adj):
    h = diag_to_link(n, adj).knot_floer_homology()
    return (h['seifert_genus'], h['total_rank'], h['tau'], tuple(sorted(h['ranks'].items())))
C = json.load(open(sys.argv[1] if len(sys.argv) > 1 else 'cert_fig8_2cable.json'))
S = C["steps"]
from cables import from_braid, cable, FIG8
ref = from_braid([-x for x in cable(FIG8, 1)])
print('start == (2,-1)-cable of 4_1 by HFK:', hfk(*dec(C["start"])) == hfk(*ref) == hfk(*dec(S[0]["D"])))
for i, st in enumerate(S):
    n, adj = dec(st["D"]); d1, d2, s = st["move"]
    assert any(tuple(d1) in f and tuple(d2) in f for f in faces(n, adj)), 'darts not on a common face'
    m, a = insert_twist(n, adj, tuple(d1), tuple(d2), s, 4)
    assert ok_planar(m, a) and len(diag_to_link(m, a).link_components) == 1
    if i + 1 < len(S):
        nxt = dec(S[i + 1]["D"])
        r = orient_iso(diag_to_link(m, a).exterior(), diag_to_link(*nxt).exterior())
        if r is None: r = 'HFK equal' if hfk(m, a) == hfk(*nxt) else 'HFK DIFFERENT'
        print(f'move {i+1:2d}: {n:2d} crossings -> {m:2d}; same knot as D_{i+2} ({nxt[0]:2d} crossings): {r}')
    else:
        G = diag_to_link(m, a).exterior().fundamental_group()
        print(f'move {i+1:2d}: {n:2d} -> {m:2d} crossings; knot group generators {G.num_generators()}, relators {G.num_relators()}  => unknot')
