"""Convert the certificates cert_*.json (older formats) into fourmove-cert/2 certificates in results/.

The PD-only certificates name each move by darts (crossing, slot) of the diagram from which the PD code was
exported, but a PD code fixes the slots of a crossing only up to a rotation by 2 (it starts at the incoming
under strand).  For each move we therefore try both rotations at the two crossings involved and keep the
choices for which the darts lie on a common face and the result is the same link as the next diagram.
The new certificate stores the diagram explicitly, so it no longer depends on this choice.
usage: python3 convert_old.py
"""
import itertools, os, warnings
warnings.filterwarnings('ignore')
from fm import insert_twist, faces, diag_to_link
from certlib import FORMAT, enc, dec, pd_of, pd_to_diag, same_link, is_end, load, save
from cables import cable, TREF, FIG8

OLD = {
    'cert_trefoil_2_7_cable.json': dict(
        out='trefoil_2_7_cable.json', components=1, end='unknot', start={'braid': cable(TREF, 1)},
        description='(2,7)-cable of the right-handed trefoil (13 crossings) to the unknot'),
    'cert_trefoil_2_5_cable.json': dict(
        out='trefoil_2_5_cable.json', components=1, end='unknot', start={'braid': cable(TREF, -1)},
        description='(2,5)-cable of the right-handed trefoil (13 crossings) to the unknot'),
    'cert_trefoil_parallel_2cable_to_Hopf.json': dict(
        out='trefoil_parallel_2cable_to_hopf.json', components=2, end='hopf', start={'braid': cable(TREF, 0)},
        description='parallel 2-cable of the right-handed trefoil (2 components, linking number 3) to the Hopf link'),
    'cert_T25_2_11_cable.json': dict(
        out='T25_2_11_cable.json', components=1, end='unknot', start={'braid': cable([1] * 5, 1)},
        description='(2,11)-cable of T(2,5) (21 crossings) to the unknot'),
}


def resolve(D, d1, d2, s, nxt, comps, end):
    """Rotations (r1, r2) for which the move is valid and gives the next link (or `end`)."""
    n, adj = D
    good = []
    for r1, r2 in itertools.product((0, 2), repeat=2):
        if d1[0] == d2[0] and r1 != r2:
            continue
        e1, e2 = (d1[0], (d1[1] - r1) % 4), (d2[0], (d2[1] - r2) % 4)
        if not any(e1 in f and e2 in f for f in faces(n, adj)):
            continue
        m, a = insert_twist(n, adj, e1, e2, s, 4)
        if len(diag_to_link(m, a).link_components) != comps:
            continue
        v, how, _ = same_link((m, a), nxt, comps) if nxt is not None else is_end(m, a, end)
        if v:
            good.append(((r1, r2), (list(e1), list(e2), s), how))
    return good


def convert_pd(src, spec):
    C = load(src)
    S = C['steps']
    diags = [pd_to_diag(st['PD']) for st in S]
    steps = []
    for i, st in enumerate(S):
        mv = st['move']
        good = resolve(diags[i], tuple(mv['dart1']), tuple(mv['dart2']), mv['sign'],
                       diags[i + 1] if i + 1 < len(S) else None, spec['components'], spec['end'])
        if not good:
            raise SystemExit(f'{src}: move {i+1} could not be resolved')
        good.sort(key=lambda g: (g[0] != (0, 0), g[0]))
        print(f'  move {i+1:2d}: valid rotations {[g[0] for g in good]}, using {good[0][0]} [{good[0][2]}]')
        steps.append({'D': enc(*diags[i]), 'PD': pd_of(*diags[i]), 'move': good[0][1]})
    return steps


def convert_fig8():
    C = load('cert_fig8_2cable.json')
    steps = []
    for st in C['steps']:
        D = dec(st['D'])
        steps.append({'D': enc(*D), 'PD': pd_of(*D), 'move': st['move']})
    return dict(format=FORMAT, components=1, end='unknot',
                start={'braid': [-x for x in cable(FIG8, 1)]},
                description='(2,-1)-cable of the figure-eight knot (17 crossings; the mirror image of the '
                            '(2,1)-cable) to the unknot',
                source='cert_fig8_2cable.json', steps=steps)


if __name__ == '__main__':
    os.makedirs('results', exist_ok=True)
    for src, spec in OLD.items():
        print(src)
        steps = convert_pd(src, spec)
        cert = dict(format=FORMAT, components=spec['components'], end=spec['end'], start=spec['start'],
                    description=spec['description'], source=src, steps=steps)
        save(cert, os.path.join('results', spec['out']))
    print('cert_fig8_2cable.json')
    save(convert_fig8(), 'results/fig8_2cable.json')
    print('written to results/')
