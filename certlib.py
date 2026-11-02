"""Certificates of 4-move equivalence: format, encoding and checks.

Certificate format (format = "fourmove-cert/2"), a JSON object with
  description : text
  components  : number of components of every link in the chain (1 for knots)
  start       : how D_0 is specified, one of
                  {"braid": [..]}  closure of a braid word (spherogram convention, generator i = +i)
                  {"name": "4_1"}  a knot or link name that spherogram.Link accepts
                  {"cable": {"knot": "5_2", "q": 1}}  the (2,q)-cable of that knot (cablelib.cable_diagram)
  end         : what the last move produces, one of
                  "unknot", "unlink", "hopf", {"known": "K12n714"}  (a knot of <= 12 crossings, or of 13 crossings
                  with a certificate results/13/<name>.json, which check.py then checks as well)
  steps       : list of {"D": {"n": n, "adj": [[c, i, d, j], ...]}, "PD": [...], "move": [dart1, dart2, sign]}
Step i applies the 4-move `move` to D_i (insert four half twists of the given sign between the edges that start
at dart1 and dart2, which lie on a common face of D_i); the result must be the same link as D_{i+1}, and after the
last move the result must be `end`.  D is authoritative; PD is stored for convenience and is checked to match D.
Diagram convention: slots 0,1,2,3 counterclockwise at each crossing, the strand through slots 0 and 2 is under.
"""
import json, random
from fm import insert_twist, ok_planar, diag_to_link, link_to_diag, simplify, faces
import spherogram

FORMAT = "fourmove-cert/2"


# ---------------------------------------------------------------- encoding
def enc(n, adj):
    return {"n": n, "adj": [[c, i, d, j] for (c, i), (d, j) in sorted(adj.items())]}


def dec(e):
    return e["n"], {(c, i): (d, j) for c, i, d, j in e["adj"]}


def pd_of(n, adj):
    """PD code read directly from the diagram: entry k lists the edge labels at slots 0,1,2,3 of crossing k."""
    lab = {}
    for (c, i), (d, j) in sorted(adj.items()):
        if (c, i) not in lab:
            lab[(c, i)] = lab[(d, j)] = len(lab) // 2
    return [[lab[(c, i)] for i in range(4)] for c in range(n)]


def pd_to_diag(pd):
    where = {}
    for k, x in enumerate(pd):
        for p, e in enumerate(x):
            where.setdefault(e, []).append((k, p))
    adj = {}
    for e, ds in where.items():
        if len(ds) != 2:
            raise ValueError(f"edge label {e} occurs {len(ds)} times")
        a, b = ds
        adj[a] = b
        adj[b] = a
    return len(pd), adj


# ---------------------------------------------------------------- diagram isomorphism
def canonical_code(n, adj):
    """A complete invariant of a connected diagram on the 2-sphere up to orientation-preserving homeomorphism
    (preserving over/under).  An isomorphism may rotate the slots of a crossing by 2, so a traversal renumbers
    the slots of each newly reached crossing so that the arriving slot is 0 or 1."""
    if n == 0:
        return ()
    best = None
    for c0 in range(n):
        for o0 in (0, 2):
            lab = {c0: 0}
            off = {c0: o0}
            order = [c0]
            code = []
            q = 0
            while q < len(order):
                x = order[q]
                q += 1
                row = []
                for k in range(4):
                    y, j = adj[(x, (k + off[x]) % 4)]
                    if y not in lab:
                        lab[y] = len(order)
                        order.append(y)
                        off[y] = 0 if j in (0, 1) else 2
                    row.append((lab[y], (j - off[y]) % 4))
                code.append(tuple(row))
                if best is not None and tuple(code) > best[:len(code)]:
                    break
            else:
                if len(order) != n:
                    raise ValueError("diagram is not connected")
                code = tuple(code)
                if best is None or code < best:
                    best = code
    return best


def same_diagram(A, B):
    return A[0] == B[0] and canonical_code(*A) == canonical_code(*B)


def _simplified(A, mode, seed):
    random.seed(seed)
    L = diag_to_link(*A)
    L.simplify(mode)
    return link_to_diag(L) if len(L.crossings) else (0, {})


def reidemeister_match(A, B, tries=60, seed0=0):
    """Try to change diagram A into a diagram isomorphic to B by spherogram's Reidemeister simplification
    (which only uses Reidemeister moves), with random seeds seed0, seed0+1, ...
    Returns a witness {"mode", "seed"} (seed None for the deterministic modes) or None.  None means
    'not found', not 'different'."""
    target = canonical_code(*B)
    if A[0] == B[0] and canonical_code(*A) == target:
        return {"mode": "identical", "seed": None}
    for mode in ('basic', 'level', 'global'):
        for t in range(tries if mode == 'global' else 1):
            seed = seed0 + t
            C = _simplified(A, mode, seed)
            if C[0] == B[0] and canonical_code(*C) == target:
                return {"mode": mode, "seed": seed}
    return None


def reidemeister_meet(A, B, tries=300, modes=('level', 'global')):
    """Search seeds a, b such that the simplifications of A (seed a) and of B (seed b) are isomorphic diagrams,
    so that A and B are related by Reidemeister moves through a common diagram.  Returns a witness or None."""
    for mode in modes:
        seenA = {}
        seenB = {}
        for t in range(tries):
            for X, mine, other, side in ((A, seenA, seenB, 'A'), (B, seenB, seenA, 'B')):
                C = _simplified(X, mode, t)
                key = (C[0], canonical_code(*C))
                mine.setdefault(key, t)
                if key in other:
                    a, b = (t, other[key]) if side == 'A' else (other[key], t)
                    return {"mode": mode, "seed": a, "seed_other": b}
    return None


def replay(A, B, w):
    """Replay a witness found by reidemeister_match (or by reidemeister_meet, if it has "seed_other")."""
    if "seed_other" in w:
        C1 = _simplified(A, w["mode"], w["seed"])
        C2 = _simplified(B, w["mode"], w["seed_other"])
        return C1[0] == C2[0] and canonical_code(*C1) == canonical_code(*C2)
    if w["mode"] == "identical":
        return A[0] == B[0] and canonical_code(*A) == canonical_code(*B)
    C = _simplified(A, w["mode"], w["seed"])
    return C[0] == B[0] and canonical_code(*C) == canonical_code(*B)


def regina_link(n, adj):
    import regina
    return regina.Link.fromPD([[x + 1 for x in c] for c in diag_to_link(n, adj).PD_code()])


REGINA_HMAX = 2        # largest rewrite height searched when no witness is recorded


def regina_rewrite(A, B, hmax=None, seed=None, height=None):
    """Search a Reidemeister path from A to B up to mirror image: simplify A by spherogram (mode 'global', given
    seed), then let Regina enumerate every diagram reachable from it by Reidemeister moves with at most h extra
    crossings (h = 0, 1, ..., hmax), and compare Regina's diagram signatures (which identify diagrams up to
    relabelling, isotopy of the sphere, mirror image and reversal) with that of B.
    Returns a witness {"regina": h, "seed": seed} (h = -1: equal signatures without rewriting) or None.
    With `height` given, only that height is tried (replay)."""
    try:
        import regina
    except ImportError:
        return None
    if A[0] == 0 or B[0] == 0:
        return None
    if hmax is None:
        hmax = REGINA_HMAX
    seeds = [seed] if seed is not None else [0, 1, 2]
    target = regina_link(*B).sig()
    for s in seeds:
        C = _simplified(A, 'global', s)
        if C[0] == 0:
            continue
        L = regina_link(*C)
        if L.sig() == target:
            return {"regina": -1, "seed": s}
        for h in ([height] if height is not None else range(hmax + 1)):
            if h < 0:
                continue
            hit = []
            L.rewrite(h, 1, lambda sig, K: (sig == target) and (hit.append(1) or True))
            if hit:
                return {"regina": h, "seed": s}
        if height is not None:
            break
    return None


def regina_method(w, A=None, B=None):
    """Method string of a Regina witness.  With diagrams A, B (an intermediate step, where the mirror image matters),
    the mirror image is excluded when the Jones polynomials of A and B agree and differ from that of the mirror of B
    (Regina's exact computation): then A is not related to the mirror of B, so A and B are related by Reidemeister
    moves."""
    how = f"rewrite height {w['regina']}, seed {w['seed']}"
    if A is not None:
        jA, jB, jBm = (str(regina_link(*X).jones()) for X in (A, B, mirror(*B)))
        if jA == jB != jBm:
            return f"Regina (Reidemeister moves; {how}; mirror image excluded by the Jones polynomial)"
    return f"Regina (Reidemeister moves up to mirror image; {how})"


# ---------------------------------------------------------------- invariants
def orient_isometric(M, N):
    """True/False for hyperbolic M, N (orientation-preserving isometry of the exteriors); None if undecided."""
    try:
        if M.solution_type() != 'all tetrahedra positively oriented' or \
           N.solution_type() != 'all tetrahedra positively oriented':
            return None
        isos = M.is_isometric_to(N, return_isometries=True)
    except Exception:
        return None
    if not isos:
        return False
    return any(round(A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]) == 1 for iso in isos for A in iso.cusp_maps())


def hfk(n, adj):
    h = diag_to_link(n, adj).knot_floer_homology()
    return (h['seifert_genus'], h['total_rank'], h['tau'], tuple(sorted(h['ranks'].items())))


def same_link(A, B, components, witness=None, tries=60):
    """Decide whether diagrams A and B represent the same link (up to orientation), by the strongest method
    available.  `witness` = {"dir": "forward"|"backward", "mode", "seed"} replays a recorded Reidemeister
    simplification of A onto B (forward) or of B onto A (backward).
    Returns (verdict, method, witness): verdict True/False/None."""
    if witness is not None:
        X, Y = (A, B) if witness['dir'] == 'forward' else (B, A)
        if 'regina' in witness:
            if regina_rewrite(X, Y, seed=witness['seed'], height=witness['regina']):
                return True, regina_method(witness, A, B), witness
        elif replay(X, Y, witness):
            return True, 'Reidemeister', witness
    for d, (X, Y) in (('forward', (A, B)), ('backward', (B, A))):
        w = reidemeister_match(X, Y, tries=tries)
        if w is not None:
            return True, 'Reidemeister', dict(dir=d, **w)
    w = reidemeister_meet(A, B, tries=max(tries // 10, 30))
    if w is not None:
        return True, 'Reidemeister', dict(dir='forward', **w)
    w = regina_rewrite(A, B)
    if w is not None:
        return True, regina_method(w, A, B), dict(dir='forward', **w)
    r = orient_isometric(diag_to_link(*A).exterior(), diag_to_link(*B).exterior())
    if r is not None:
        return r, 'isometry', None
    if components == 1:
        return hfk(*A) == hfk(*B), 'HFK', None
    return None, 'undecided', None


def mirror(n, adj):
    """Mirror image (switch every crossing): rotate the slots of every crossing by 1."""
    return n, {(c, (i + 1) % 4): (d, (j + 1) % 4) for (c, i), (d, j) in adj.items()}


def end_targets(end):
    """Diagrams that the last result may be simplified onto by Reidemeister moves."""
    if end == 'unknot':
        return [(0, {})]
    if end == 'hopf':
        H = link_to_diag(spherogram.Link('L2a1'))
        return [H, mirror(*H)]
    if isinstance(end, dict) and 'known' in end:
        # a knot and its mirror image are 4-move trivial together, so either suffices
        K = link_to_diag(spherogram.Link(end['known']))
        return [K, mirror(*K)]
    return []


def is_end(n, adj, end, witness=None, tries=60):
    """Check that the diagram represents `end`.  Returns (verdict, method, witness).
    `witness` = {"target": k, "mode", "seed"} replays a Reidemeister simplification onto end_targets(end)[k]."""
    T = end_targets(end)
    if witness is not None:
        B = T[witness['target']]
        if 'regina' in witness:
            if regina_rewrite((n, adj), B, seed=witness['seed'], height=witness['regina']):
                return True, regina_method(witness), witness
        elif replay((n, adj), B, witness):
            return True, 'Reidemeister', witness
    for k, B in enumerate(T):
        w = reidemeister_match((n, adj), B, tries=tries)
        if w is not None:
            return True, 'Reidemeister', dict(target=k, **w)
    for k, B in enumerate(T[:1]):        # Regina's signatures do not distinguish mirror images
        w = regina_rewrite((n, adj), B)
        if w is not None:
            return True, regina_method(w), dict(target=k, **w)
    L = diag_to_link(n, adj)
    if end == 'unknot':
        G = L.exterior().fundamental_group()
        return (len(L.link_components) == 1 and G.num_generators() == 1 and G.num_relators() == 0), \
            'pi_1 = Z', None
    if end == 'unlink':
        return simplify(n, adj)[0] == 0, 'Reidemeister', None
    if isinstance(end, dict) and 'known' in end:
        name = end['known']
        try:
            ids = [str(x) for x in L.exterior().identify()]
        except Exception:
            ids = []
        if any(x.startswith(name + '(') for x in ids):
            return True, f'isometry with the exterior of {name} (SnapPy identify; mirror image allowed)', None
        if len(L.link_components) == 1:
            ref = link_to_diag(spherogram.Link(name))
            return hfk(n, adj) in (hfk(*ref), hfk(*mirror(*ref))), f'HFK equal to {name} or its mirror', None
    return None, 'undecided', None


def start_diagram(start):
    if 'braid' in start:
        return link_to_diag(spherogram.Link(braid_closure=start['braid']))
    if 'name' in start:
        return link_to_diag(spherogram.Link(start['name']))
    if 'cable' in start:
        from cablelib import cable_diagram
        return cable_diagram(start['cable']['knot'], start['cable']['q'])
    raise ValueError(f'unknown start {start!r}')


# ---------------------------------------------------------------- the checker
def check(cert, log=print, tries=60, record=False):
    """Check a certificate.  Returns (ok, list of (step, method)).
    Recorded witnesses (cert["start_R"], step["R"]) are replayed; without one, a Reidemeister simplification is
    searched with `tries` random seeds.  With record=True, the witnesses found are written into `cert`."""
    if cert.get('format') != FORMAT:
        raise ValueError(f"not a {FORMAT} certificate")
    comps = cert['components']
    S = cert['steps']
    methods = []
    ok = True
    D0 = dec(S[0]['D'])
    v, how, w = same_link(start_diagram(cert['start']), D0, comps, cert.get('start_R'), tries)
    if record and w:
        cert['start_R'] = w
    log(f"start: D_0 ({D0[0]} crossings) is {cert['start']}: {v} [{how}]")
    methods.append(('start', how))
    ok &= v is True
    for i, st in enumerate(S):
        n, adj = dec(st['D'])
        if not ok_planar(n, adj):
            log(f"move {i+1}: D_{i} is not planar"); return False, methods
        if pd_to_diag(st['PD']) != (n, adj):
            log(f"move {i+1}: PD does not match D_{i}"); return False, methods
        d1, d2, s = tuple(st['move'][0]), tuple(st['move'][1]), st['move'][2]
        if not any(d1 in f and d2 in f for f in faces(n, adj)):
            log(f"move {i+1}: darts not on a common face"); return False, methods
        m, a = insert_twist(n, adj, d1, d2, s, 4)
        if not ok_planar(m, a) or len(diag_to_link(m, a).link_components) != comps:
            log(f"move {i+1}: result is not a planar {comps}-component diagram"); return False, methods
        if i + 1 < len(S):
            nxt = dec(S[i + 1]['D'])
            v, how, w = same_link((m, a), nxt, comps, st.get('R'), tries)
            log(f"move {i+1:2d}: {n:2d} -> {m:2d} crossings; same as D_{i+1} ({nxt[0]:2d} crossings): {v} [{how}]")
        else:
            v, how, w = is_end(m, a, cert['end'], st.get('R'), tries)
            log(f"move {i+1:2d}: {n:2d} -> {m:2d} crossings; is {cert['end']}: {v} [{how}]")
        if record and w:
            st['R'] = w
        methods.append((i + 1, how))
        ok &= v is True
    return ok, methods


def load(path):
    return json.load(open(path))


def save(cert, path):
    """Write atomically (a temporary file, then rename), so that an interrupted run leaves no partial file."""
    import os
    tmp = path + '.tmp'
    with open(tmp, 'w') as f:
        json.dump(cert, f, separators=(',', ':'))
        f.write('\n')
    os.replace(tmp, path)
