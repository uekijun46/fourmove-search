"""Build a fourmove-cert/2 certificate from a forward run of mitm.py that reached a target.

usage: python3 mitm_cert.py OUT TAG NODE END [OUTFILE]
  NODE  a beam node id, or PID:MI for the child given by move index MI of beam node PID
  END   unknot | a knot name of at most 13 crossings (K13 needs results/13/<name>.json)
The chain is: the prefix of cable_search.prefix (4-moves between the parallel strands), then the polished start and
the beam steps (each polished diagram is replayed from the recorded seed), and the last move to the end.
"""
import os, sys, pickle, json, warnings
warnings.filterwarnings('ignore')
from fm import insert_twist
from table_search import moves_of
from certlib import FORMAT, enc, dec, pd_of, check, save, _simplified
from mitm import cable_start


def load_nodes(out, tag):
    recs = {}
    with open(os.path.join(out, tag + '.nodes'), 'rb') as f:
        while True:
            try:
                r = pickle.load(f)
            except Exception:
                break
            recs[r[0]] = r
    return recs


def build(out, tag, node, end):
    recs = load_nodes(out, tag)
    extra = None
    if isinstance(node, str) and ':' in node:
        pid, mi = map(int, node.split(':'))
        nid, extra = pid, mi
    else:
        nid = int(node)
    path = []
    cur = nid
    while cur is not None:
        r = recs[cur]
        path.append(r)
        cur = r[1]
    path.reverse()
    lab = path[0][2]
    K, q = lab[1], lab[2]
    D, pre = cable_start(K, q)
    P = _simplified(D, 'global', path[0][5])
    assert enc(*P) == path[0][3], 'start polish does not replay'
    steps = [{'D': enc(*Dp), 'PD': pd_of(*Dp), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for Dp, mv in pre]
    start_R = None
    # the prefix ends at cable_diagram(K, qq) = D; the first beam diagram is its polish with seed s0
    if steps:
        steps[-1]['R'] = {'mode': 'global', 'seed': path[0][5]}
    else:
        start_R = {'mode': 'global', 'seed': path[0][5]}
    for r in path[1:]:
        mv = moves_of(*P)[r[2]]
        raw = insert_twist(*P, mv[0], mv[1], mv[2], 4)
        Q = _simplified(raw, 'global', r[5])
        assert enc(*Q) == r[3], 'polish does not replay'
        steps.append({'D': enc(*P), 'PD': pd_of(*P), 'move': [list(mv[0]), list(mv[1]), mv[2]],
                      'R': {'mode': 'global', 'seed': r[5]}})
        P = Q
    if extra is not None:
        mv = moves_of(*P)[extra]
        steps.append({'D': enc(*P), 'PD': pd_of(*P), 'move': [list(mv[0]), list(mv[1]), mv[2]]})
    else:
        # the last beam diagram itself is the end: drop its witness from the previous step
        steps[-1].pop('R', None)
    cert = dict(format=FORMAT, components=1, start={'cable': {'knot': K, 'q': q}},
                end='unknot' if end == 'unknot' else {'known': end},
                description=f'(2,{q})-cable of {K} to {end}', steps=steps)
    if start_R:
        cert['start_R'] = start_R
    return cert


if __name__ == '__main__':
    out, tag, node, end = sys.argv[1:5]
    cert = build(out, tag, node, end)
    ok, methods = check(cert, tries=60, record=True)
    print('OK' if ok else 'FAILED', methods)
    dest = sys.argv[5] if len(sys.argv) > 5 else os.path.join(out, f'{tag}_{node}.json')
    save(cert, dest)
    print('saved', dest)
