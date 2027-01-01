"""(2,q)-cables of knots as diagrams.

The (2,q)-cable C_{2,q}(K) (q odd) is the satellite of K whose pattern is the torus knot T(2,q) in the solid torus,
framed by the Seifert framing of K.  From a diagram of K with writhe w, the blackboard double is the 2-component
parallel with linking number w; inserting k = q - 2w half twists between the two lanes of one edge gives
C_{2,q}(K) (dbl.double_diagram, fm.insert_twist).

Since a 4-move between the two parallel strands changes q by 4, all C_{2,q}(K) with q = 1 mod 4 are 4-move
equivalent, and so are those with q = 3 mod 4.  The mirror image of C_{2,q}(K) is C_{2,-q}(mirror K).
"""
import spherogram
from fm import link_to_diag, diag_to_link, insert_twist, faces
from dbl import double_diagram


def writhe(n, adj):
    return sum(c.sign for c in diag_to_link(n, adj).crossings)


def twist_sign():
    """The sign argument of insert_twist that gives positive crossings between two parallel co-oriented strands."""
    if not hasattr(twist_sign, 's'):
        n, adj = link_to_diag(spherogram.Link('3_1'))
        m, a = double_diagram(n, adj)
        f, d0, d1 = _lane_face(m, a)
        r = insert_twist(m, a, d0, d1, +1, 1)
        twist_sign.s = +1 if writhe(*r) > writhe(m, a) else -1
    return twist_sign.s


def _lane_face(m, a):
    ld = double_diagram.lane_dart
    d0, d1 = ld(0, 0, 0), ld(0, 0, 1)
    e0, e1 = {d0, a[d0]}, {d1, a[d1]}
    for f in faces(m, a):
        A = [x for x in f if x in e0]
        B = [x for x in f if x in e1]
        if A and B:
            return f, A[0], B[0]
    raise ValueError('no face meets both lanes')


def cable_diagram(name, q, diagram=None):
    """Diagram of C_{2,q}(K) for the knot K = spherogram.Link(name) (or the given diagram of K)."""
    if q % 2 == 0:
        raise ValueError('q must be odd')
    n, adj = diagram if diagram is not None else link_to_diag(spherogram.Link(name))
    w = writhe(n, adj)
    m, a = double_diagram(n, adj)
    k = q - 2 * w
    f, d0, d1 = _lane_face(m, a)
    s = twist_sign() * (1 if k > 0 else -1)
    r = insert_twist(m, a, d0, d1, s, abs(k))
    if len(diag_to_link(*r).link_components) != 1:
        raise RuntimeError('cable is not a knot')
    return r


def braid_cable(name, q):
    """C_{2,q}(K) from a braid word of K (spherogram's braid_word), as an independent construction for tests."""
    from cables import cable
    w = spherogram.Link(name).braid_word()
    e = sum(1 if x > 0 else -1 for x in w)
    return link_to_diag(spherogram.Link(braid_closure=cable(w, q - 2 * e)))


if __name__ == '__main__':
    # self-test: the two constructions agree (orientation-preserving isometry of the exteriors)
    import warnings; warnings.filterwarnings('ignore')
    from certlib import orient_isometric, reidemeister_meet, hfk

    def ext(D):
        M = diag_to_link(*D).exterior()
        for _ in range(20):
            if M.solution_type() == 'all tetrahedra positively oriented':
                break
            M.randomize()
        return M
    print('twist sign', twist_sign())
    for nm in ['3_1', '4_1', '5_1', '5_2', '6_2', '7_4', '8_19']:
        for q in (1, -1, 3):
            A, B = cable_diagram(nm, q), braid_cable(nm, q)
            r = orient_isometric(ext(A), ext(B))
            w = reidemeister_meet(A, B, tries=40)
            print(nm, q, A[0], B[0], 'isometric:', r, 'Reidemeister:', w is not None, flush=True)
