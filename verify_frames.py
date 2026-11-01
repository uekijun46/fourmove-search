import pickle
from fm import insert_twist, diag_to_link, ok_planar
from record import isomorphism
from orientcheck import orient_ok
steps = pickle.load(open('chain_frames.pkl', 'rb'))
def hfk(n, adj):
    h = diag_to_link(n, adj).knot_floer_homology()
    return (h['total_rank'], h['tau'], tuple(sorted(h['ranks'].items())))
def same(A, B):
    if A[0] == 0 or B[0] == 0:
        Z = A if A[0] else B
        if Z[0] == 0: return 'both unknot'
        G = diag_to_link(Z[0], Z[1]).exterior().fundamental_group()
        return 'unknot' if G.num_generators() == 1 and G.num_relators() == 0 else 'MISMATCH'
    r = orient_ok(diag_to_link(A[0], A[1]).exterior(), diag_to_link(B[0], B[1]).exterior())
    if r == 'orientation-preserving': return 'iso+'
    try:
        return 'HFK' if hfk(A[0], A[1]) == hfk(B[0], B[1]) else 'MISMATCH:' + str(r)
    except ValueError:
        def triv(Z):
            G = diag_to_link(Z[0], Z[1]).exterior().fundamental_group()
            return G.num_generators() == 1 and G.num_relators() == 0
        return 'both unknot (pi1=Z)' if triv(A) and triv(B) else 'MISMATCH (pi1)'
bad = 0; total = 0
prev_end = None
import sys
only = int(sys.argv[1]) if len(sys.argv) > 1 else None
for i, st in enumerate(steps):
    if only is not None and i + 1 != only:
        prev_end = st['end']; continue
    fr = st['frames']
    (n, adj, lab), kind, (d1, d2, s) = fr[0]
    if prev_end is not None:
        assert isomorphism(prev_end, (n, adj)) is not None, 'step boundary mismatch'
    m, a = insert_twist(n, adj, d1, d2, s, 4)
    assert ok_planar(m, a)
    nxt = fr[1][0] if len(fr) > 1 else st['end']
    assert isomorphism((m, a), nxt) is not None, f'step {i+1}: 4-move frame mismatch'
    res = []
    seq = [f[0] for f in fr[1:]] + [st['end']]
    for j in range(len(seq) - 1):
        A, B = seq[j], seq[j + 1]
        r = same(A, B); total += 1
        if 'MISMATCH' in r: bad += 1
        res.append(r)
    print(f'step {i+1:2d}: 4-move ok; elementary moves: {res}', flush=True)
    prev_end = st['end']
print('elementary transitions checked:', total, ' mismatches:', bad, ' final crossings:', steps[-1]['end'][0])
