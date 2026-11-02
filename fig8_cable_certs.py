"""Certificates for C_{2,-1}(4_1) and C_{2,1}(4_1) in the cable format of cable_search.py, from results/fig8_2cable.json.

The 27 moves of results/fig8_2cable.json start at the braid closure of the (2,-1)-cable of 4_1.  For q = -1 the
same steps are used with the start {"cable": {"knot": "4_1", "q": -1}} (cablelib.cable_diagram); for q = 1 every
diagram and move is replaced by its mirror image (4_1 is amphichiral, so the mirror image of C_{2,-1}(4_1) is
C_{2,1}(4_1)).  The start is then checked against cablelib.cable_diagram by Reidemeister moves.
usage: python3 fig8_cable_certs.py OUTDIR
"""
import copy, os, sys, warnings
warnings.filterwarnings('ignore')
from certlib import load, save, check, dec, enc, pd_of, mirror, canonical_code
from fm import insert_twist


def mirror_step(st):
    n, adj = dec(st['D'])
    m = mirror(n, adj)
    d1, d2, s = tuple(st['move'][0]), tuple(st['move'][1]), st['move'][2]
    target = mirror(*insert_twist(n, adj, d1, d2, s, 4))
    e1, e2 = (d1[0], (d1[1] + 1) % 4), (d2[0], (d2[1] + 1) % 4)
    for t in (-s, s):
        r = insert_twist(*m, e1, e2, t, 4)
        if r is not None and r[0] == target[0] and canonical_code(*r) == canonical_code(*target):
            return {'D': enc(*m), 'PD': pd_of(*m), 'move': [list(e1), list(e2), t]}
    raise RuntimeError('mirror move not found')


def main():
    out = sys.argv[1]
    src = load('results/fig8_2cable.json')
    for q in (-1, 1):
        C = dict(format=src['format'], components=1, start={'cable': {'knot': '4_1', 'q': q}}, end='unknot',
                 description=f'(2,{q})-cable of 4_1 to unknot (the 27 moves of results/fig8_2cable.json'
                             + (', mirrored)' if q == 1 else ')'),
                 steps=[copy.deepcopy(st) if q == -1 else mirror_step(st) for st in src['steps']])
        ok, methods = check(C, tries=3000, record=True)
        print(q, ok, methods[:2], flush=True)
        if ok:
            save(C, os.path.join(out, f'4_1_q{q:+d}.json'))


if __name__ == '__main__':
    main()
