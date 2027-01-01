"""Check a sequence of 4-moves in which every Reidemeister move is written out.

    python3 check_steps.py [FILE ...]      # default: the two files in results/explicit/

Only the Python standard library is used: no SnapPy, spherogram or Regina, and no other file of this repository.

A diagram on the 2-sphere is (n, adj): crossings 0..n-1, slots 0..3 of each crossing in counterclockwise order, the
strand through slots 0 and 2 is the under strand, and adj is the involution on the 4n slots given by the edges.
For every line of the data the program checks

  start    the first diagram is the closure of the given braid word (if the data contain a braid word);
  R1,R2,R3 the next diagram is isomorphic to the result of one move of this type on the present diagram.  All moves of
           the type (R1 and R2 only in the direction that removes crossings) are listed by the code below, and the
           results are compared by a canonical code, which is a complete invariant of connected diagrams on the
           oriented 2-sphere with over/under information;
  R2+      the present diagram is isomorphic to the result of one move R2 on the next diagram (R2 that adds crossings);
  4-move   the crossings n..n+3 of the new diagram form a row of three bigons in which no two neighbours cancel, and
           the removal of these four half twists gives back exactly the old diagram;
  end      the last diagram has no crossing (or it is the diagram `end_diagram` of the data, if there is one).

Every diagram is also checked to be connected and planar (n + 2 faces), so a face with 1, 2 or 3 edges is a disk.
"""
import sys, json


def decode(e):
    adj = {}
    for c, i, d, j in e['adj']:
        assert (c, i) not in adj and (d, j) not in adj and (c, i) != (d, j)
        adj[(c, i)] = (d, j)
        adj[(d, j)] = (c, i)
    return e['n'], adj


def rot(s, k):
    return (s[0], (s[1] + k) % 4)


def valid(D):
    """adj is a fixed-point-free involution on all slots, the diagram is connected and has n + 2 faces"""
    n, adj = D
    if n == 0:
        return adj == {}
    slots = {(c, i) for c in range(n) for i in range(4)}
    if set(adj) != slots or any(adj[adj[s]] != s or adj[s] == s for s in slots):
        return False
    seen, todo = {0}, [0]
    while todo:
        c = todo.pop()
        for i in range(4):
            d = adj[(c, i)][0]
            if d not in seen:
                seen.add(d); todo.append(d)
    if len(seen) != n:
        return False
    left, faces = set(slots), 0
    while left:
        s = left.pop(); faces += 1
        t = rot(adj[s], 1)
        while t != s:
            left.remove(t); t = rot(adj[t], 1)
    return faces == n + 2


def components(D):
    n, adj = D
    if n == 0:
        return 1
    left, k = {(c, i) for c in range(n) for i in range(4)}, 0
    while left:
        s = next(iter(left)); k += 1
        while s in left:
            left.discard(s)
            t = adj[s]
            left.discard(t)
            s = rot(t, 2)
    return k


def code(D):
    """lexicographically least list of adjacencies over all starting slots (0 or 2) and breadth-first numberings"""
    n, adj = D
    best = None
    for c0 in range(n):
        for r0 in (0, 2):
            num, r, order, out, worse = {c0: 0}, {c0: r0}, [c0], [], False
            for x in order:
                for k in range(4):
                    y, j = adj[(x, (k + r[x]) % 4)]
                    if y not in num:
                        num[y] = len(order); r[y] = j - j % 2; order.append(y)
                    out.append(4 * num[y] + (j - r[y]) % 4)
                if best is not None and out > best[:len(out)]:
                    worse = True
                    break
            if not worse:
                best = out
    return (n,) + tuple(best or ())


def remove(D, gone, passes):
    """delete the crossings in `gone`; `passes` pairs the slots of these crossings through which an arc comes in and
    leaves again.  Returns None if a closed curve without crossings would be split off."""
    n, adj = D
    if len(gone) == n:
        return (0, {}) if components(D) == 1 else None
    thru = {}
    for a, b in passes:
        thru[a] = b; thru[b] = a
    keep = [c for c in range(n) if c not in gone]
    new = {c: k for k, c in enumerate(keep)}
    res, used = {}, set()
    for c in keep:
        for i in range(4):
            t = adj[(c, i)]
            while t[0] in gone:
                used.add(t); used.add(thru[t])
                t = adj[thru[t]]
            res[(new[c], i)] = (new[t[0]], t[1])
    if used != set(thru):
        return None
    return len(keep), res


def r1(D):
    n, adj = D
    for c in range(n):
        for i in range(4):
            if adj[(c, i)] == (c, (i + 1) % 4):
                E = remove(D, {c}, [((c, (i + 2) % 4), (c, (i + 3) % 4))])
                if E is not None:
                    yield E


def r2(D):
    n, adj = D
    for a in range(n):
        for i in range(4):
            s = (a, i); t = adj[s]
            # the face with the edge from s to t is a bigon, and the arc through s and t is over (or under) at both
            if t[0] != a and a < t[0] and adj[rot(t, -1)] == rot(s, 1) and (s[1] - t[1]) % 2 == 0:
                E = remove(D, {a, t[0]}, [(rot(s, 2), rot(t, 2)), (rot(s, 3), rot(t, 1))])
                if E is not None:
                    yield E


def r3(D):
    n, adj = D
    for a in range(n):
        for i in range(4):
            s0 = (a, i); t0 = adj[s0]
            s1 = rot(t0, 1); t1 = adj[s1]
            s2 = rot(t1, 1); t2 = adj[s2]
            if rot(t2, 1) != s0 or len({s0[0], s1[0], s2[0]}) != 3 or a != min(s0[0], s1[0], s2[0]):
                continue
            edges = [(s0, t0), (s1, t1), (s2, t2)]
            if not any((p[1] - q[1]) % 2 == 0 for p, q in edges):
                continue                      # no strand is over (or under) at both ends: R3 is impossible
            # on each of the three strands the two crossings are exchanged
            f = {}
            for p, q in edges:
                f[rot(p, 2)] = q; f[rot(q, 2)] = p
            inner = {x for e in edges for x in e}
            E = {}
            for x, y in adj.items():
                if x not in inner:
                    E[f.get(x, x)] = f.get(y, y)
            for p, q in edges:
                E[rot(p, 2)] = rot(q, 2); E[rot(q, 2)] = rot(p, 2)
            yield n, E


MOVES = {'R1': r1, 'R2': r2, 'R3': r3}


def untwist(D):
    """remove the four half twists formed by the last four crossings; return (old diagram, sign, one common face)"""
    n, adj = D
    X = list(range(n - 4, n))
    hand = None
    ends = []
    for x, y in zip(X, X[1:]):
        cand = [i for i in range(4) if adj[(x, i)][0] == y and adj[(x, (i + 1) % 4)] == rot(adj[(x, i)], -1)]
        assert len(cand) >= 1, 'no bigon'
        # when the row closes up there can be two bigons; take the one that continues the row
        i = cand[0] if not ends or len(cand) == 1 else [k for k in cand if k == (ends[-1][1][1] + 1) % 4][0]
        s = (x, i); t = adj[s]
        assert (s[1] - t[1]) % 2 == 1, 'the two crossings of a bigon cancel'
        if ends:
            assert i == (ends[-1][1][1] + 1) % 4, 'the bigons do not form a row'
        h = +1 if i % 2 == 0 else -1          # the type of the half twist: is the slot i an under slot?
        assert hand in (None, h); hand = h
        ends.append((s, t))
    a, b = ends[0][0], ends[-1][1]            # outer slots: a+2, a+3 at the first crossing, b+1, b+2 at the last
    passes = []
    for s in (rot(a, 2), rot(a, 3)):
        t = s
        for k in range(3):
            t = adj[rot(t, 2)]
        passes.append((s, rot(t, 2)))
    assert {p[1] for p in passes} == {rot(b, 1), rot(b, 2)}
    return remove(D, set(X), passes), hand


def closure(word):
    """closure of a braid word; in the crossing for sigma_i^(+-1) the slots are, counterclockwise, lower left,
    lower right, upper right, upper left, up to a shift by one.  For sigma_i the strand from the lower left to the
    upper right is over, so with all strands oriented upwards sigma_i is a positive crossing."""
    m = max(abs(k) for k in word) + 1
    bottom, top, adj = [None] * m, [None] * m, {}

    def join(p, s):
        if top[p] is None:
            bottom[p] = s
        else:
            adj[top[p]] = s; adj[s] = top[p]
    for c, k in enumerate(word):
        i = abs(k) - 1
        e = 1 if k > 0 else 0
        ll, lr, ur, ul = [(c, (j + e) % 4) for j in range(4)]
        join(i, ll); join(i + 1, lr)
        top[i], top[i + 1] = ul, ur
    for p in range(m):
        adj[top[p]] = bottom[p]; adj[bottom[p]] = top[p]
    return len(word), adj


def check(data, log=print):
    assert data['format'] == 'fourmove-explicit/1'
    count = {'4-move': 0, 'R1': 0, 'R2': 0, 'R2+': 0, 'R3': 0}
    D = decode(data['start_diagram'])
    assert valid(D) and components(D) == 1
    if 'braid' in data['start']:
        B = closure(data['start']['braid'])
        assert valid(B) and code(B) == code(D), 'the first diagram is not the closure of the braid'
    most = D[0]
    for k, line in enumerate(data['lines']):
        E = decode(line['after'])
        assert valid(E) and components(E) == 1, k
        t = line['type']
        if t == '4-move':
            old, sign = untwist(E)
            assert old == D, ('4-move', k)
            assert sign == line['sign'], ('sign', k)
        elif t == 'R2+':
            goal = code(D)
            assert any(code(F) == goal for F in r2(E)), (t, k)
        else:
            goal = code(E)
            assert any(code(F) == goal for F in MOVES[t](D)), (t, k)
        count[t] += 1
        most = max(most, E[0])
        D = E
    goal = decode(data.get('end_diagram', {'n': 0, 'adj': []}))
    assert valid(goal) and code(D) == code(goal), 'the last diagram is not the one that is claimed'
    log('OK:', count, 'largest number of crossings:', most)
    return count


if __name__ == '__main__':
    for f in sys.argv[1:] or ['results/explicit/fig8_2cable_moves.json', 'results/explicit/cable_picture.json']:
        print(f, end='  ')
        check(json.load(open(f)))
