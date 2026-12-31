#!/usr/bin/env python3
"""Checks sequences of 4-moves and Reidemeister moves between knot diagrams.  Python standard library only.

    python3 check_moves.py FILE [FILE ...] [--start NAME] [--table] [--antiparallel]

A diagram with n crossings is a list a of length 4n: the crossing c has the darts 4c, 4c+1, 4c+2, 4c+3 in counterclockwise
order, the strand through 4c and 4c+2 is the under strand, and a[d] is the dart that is joined to d by an edge.
Lines of a file:
    K name                       a new sequence begins (a file with one sequence may leave it out)
    B n g1 g2 ...                the first diagram is the closure of the braid g1 g2 ... with n strands (3 is sigma_3, -3 its inverse)
    S n a...                     the first diagram
    M d1 d2 s                    a 4-move: four half twists of the sign s between the edges of the darts d1 and d2, which lie on a common face
    R1 d / R2 d                  a Reidemeister move of type I or II that removes the crossing (the two crossings) at the face of d with one (two) edges
    P s m t k n a...             an arc move: the arc with m crossings that begins at the dart s and is over (or under) at all of them is replaced by
                                 an arc with k crossings of the same kind; n a... is the new diagram, in which the new arc begins at the dart t
    I n a...                     the same diagram on the sphere with other numbers (seen from the front or from behind)
Every sequence has to end at the diagram without crossings.
With --antiparallel, the program also checks that the two strands of every 4-move have opposite directions."""
import sys
from collections import Counter

opp = lambda d: d ^ 2
nxt = lambda a, d: a[d] - a[d] % 4 + (a[d] + 1) % 4               # the next dart of the same face


def faces(a):
    seen, out = set(), []
    for d in range(len(a)):
        if d not in seen:
            f, e = [], d
            while e not in seen:
                seen.add(e); f.append(e); e = nxt(a, e)
            out.append(f)
    return out


def valid(a):
    """a is a diagram on the sphere of a knot"""
    N = len(a)
    if N == 0:
        return True
    if N % 4 or any(not 0 <= p < N or p == d or a[p] != d for d, p in enumerate(a)) or len(faces(a)) != N // 4 + 2:
        return False
    d, k = opp(a[0]), 1
    while d != 0:
        d = opp(a[d]); k += 1
    return k == N // 2                                              # one component; with N/4 + 2 faces, the diagram lies on the sphere


def closure(n, word):
    """the closure of a braid; in sigma_j, the strand from the bottom left to the top right is over"""
    a, top, bot = [None] * (4 * len(word)), [None] * n, [None] * n
    def join(x, y):
        a[x] = y; a[y] = x
    for c, g in enumerate(word):
        j = abs(g) - 1; BR, TR, TL, BL = (0, 1, 2, 3) if g > 0 else (1, 2, 3, 0)
        for s, b in ((j, BL), (j + 1, BR)):
            if top[s] is None:
                bot[s] = 4 * c + b
            else:
                join(top[s], 4 * c + b)
        top[j], top[j + 1] = 4 * c + TL, 4 * c + TR
    for s in range(n):
        join(top[s], bot[s])
    return a


def match(a, b, d0, e0, back=False):
    """extend d0 -> e0 to an isomorphism; a and b may have ends (strings).  The number of darts that are matched, or 0"""
    m, st = {}, [(d0, e0)]
    while st:
        d, e = st.pop()
        if isinstance(d, str) or isinstance(e, str):
            if d != e:
                return 0
            continue
        if d in m:
            if m[d] != e:
                return 0
            continue
        if (d % 2 != e % 2) != back:                                # seen from behind, over and under are exchanged
            return 0
        for j in range(4):
            m[d - d % 4 + (d + j) % 4] = e - e % 4 + ((e - j) % 4 if back else (e + j) % 4)
        for j in range(4):
            x = d - d % 4 + (d + j) % 4; st.append((a[x], b[m[x]]))
    return len(m) if len(set(m.values())) == len(m) else 0


def isomorphic(a, b):
    return len(a) == len(b) and (not a or any(match(a, b, 0, e, bk) == len(a) for e in range(len(b)) for bk in (False, True)))


def delete(a, rm):
    """erase the crossings rm; the strands go straight on.  a: dict (darts and the ends 'A', 'B') or list"""
    items = a.items() if isinstance(a, dict) else enumerate(a); b = dict(items); out = {}
    for d, p in b.items():
        if not isinstance(d, str) and d // 4 in rm:
            continue
        for _ in range(len(b) + 1):
            if isinstance(p, str) or p // 4 not in rm:
                break
            p = b[opp(p)]
        else:
            raise AssertionError('a component disappears')
        out[d] = p
    return out


def renumber(b):
    cs = sorted({d // 4 for d in b}); nr = {c: i for i, c in enumerate(cs)}
    return [4 * nr[b[4 * c + j] // 4] + b[4 * c + j] % 4 for c in cs for j in range(4)]


def cut(a, s, m):
    """erase the arc that begins at the dart s and passes m crossings, always over or always under; the ends of the rest: 'A', 'B'"""
    b = dict(enumerate(a)); rm, d = set(), s
    for i in range(m):
        assert d % 2 == s % 2 and d // 4 not in rm, 'not an over or under arc'
        rm.add(d // 4); z = opp(d); d = a[z]
    if m:
        P, Q = a[s], a[z]; assert P != z                            # the arc is not the whole knot
    else:
        P, Q = a[s], s                                              # an edge without crossings
    b['A'], b['B'], b[P], b[Q] = P, Q, 'A', 'B'
    return delete(b, rm)


def four_move(a, d1, d2, s):
    assert s in (1, -1) and any(d1 in f and d2 in f for f in faces(a)) and d1 != d2 and a[d1] != d2, 'not two edges of a common face'
    n, b = len(a), list(a) + [None] * 16; P, Q, R, S = a[d1], d1, a[d2], d2; BL, BR, TR, TL = (0, 1, 2, 3) if s > 0 else (3, 0, 1, 2)
    def join(x, y):
        b[x] = y; b[y] = x
    for t in range(3):
        join(n + 4 * t + TL, n + 4 * t + 4 + BL); join(n + 4 * t + TR, n + 4 * t + 4 + BR)
    join(n + BL, S); join(n + BR, P); join(n + 12 + TL, R); join(n + 12 + TR, Q)
    return b


def antiparallel(a, d1, d2):
    """d1 and d2 are darts of a common face, walked along in the same sense; the strands have opposite directions if and only if
    the knot, with some orientation, runs from d1 to a[d1] and from d2 to a[d2], or from a[d1] to d1 and from a[d2] to d2"""
    ent, d = set(), 0
    while True:                                                     # ent: the darts at which the knot enters a crossing
        ent.add(a[d]); d = opp(a[d])
        if d == 0:
            return (d1 in ent) == (d2 in ent)


def check(lines, anti=False):
    """replays one sequence; returns the first diagram and some numbers"""
    cur = start = braid = None; prev = ''; st = Counter(); top = low = 0
    for ln in lines:
        w = ln.split()
        if not w:
            continue
        k, v = w[0], list(map(int, w[1:]))
        if k == 'B':
            braid = closure(v[0], v[1:]); continue
        elif k == 'S':
            cur = start = v[1:]; assert len(cur) == 4 * v[0]
            assert braid is None or isomorphic(braid, cur), 'the first diagram is not the closure of the braid'
        elif k == 'M':
            assert not anti or antiparallel(cur, v[0], v[1]), 'a parallel 4-move'; st['anti'] += antiparallel(cur, v[0], v[1])
            cur = four_move(cur, *v)
        elif k == 'R1':
            d = v[0]; p = cur[d]; assert p // 4 == d // 4 and (p - d) % 2 == 1, 'R1'; cur = renumber(delete(cur, {d // 4}))
        elif k == 'R2':
            d = v[0]; e = nxt(cur, d); assert nxt(cur, e) == d and d // 4 != e // 4 and d % 2 == cur[d] % 2, 'R2'; cur = renumber(delete(cur, {d // 4, e // 4}))
        elif k == 'P':
            s, m, t, q, n = v[:5]; new = v[5:]; assert len(new) == 4 * n and valid(new) and (m == 0 or q == 0 or s % 2 == t % 2), 'arc move'
            x, y = cut(cur, s, m), cut(new, t, q); assert len(x) == len(y) and match(x, y, x['A'], y['A']) == len(x) - 2, 'the rest of the diagram changes'; cur = new
        elif k == 'I':
            assert len(v) - 1 == 4 * v[0] and isomorphic(cur, v[1:]), 'not the same diagram'; cur = v[1:]
        else:
            raise ValueError(k)
        assert valid(cur), 'not a diagram of a knot'; st[k] += 1; top = max(top, len(cur) // 4)
        if k != 'M' and not (k == 'R2' and prev in ('M', 'R2')):
            low = max(low, len(cur) // 4)                           # not counting the diagrams while a 4-move is carried out
        prev = k
    assert not cur, 'the last diagram has crossings'
    return start, st, top, low


def sequences(fn):
    nm, b = None, []
    for l in open(fn):
        if l[0] == 'K':
            if b:
                yield nm, b
            nm, b = l.split()[1], []
        else:
            b.append(l)
    if b:
        yield nm, b


if __name__ == '__main__':
    A = [x for x in sys.argv[1:] if x[0] != '-']; names = set(); R = {}
    for fn in A:
        for nm, b in sequences(fn):
            s, st, top, low = check(b, '--antiparallel' in sys.argv); nm = nm or fn; assert nm not in names; names.add(nm); n = len(s) // 4
            if '--table' in sys.argv:
                R.setdefault(n, []).append((st['M'], st['P'], top, low))
            else:
                print(f'OK {nm}: {n} crossings' + (' (closure of the braid)' if any(l[0] == 'B' for l in b) else '') + f", {st['M']} four-moves ({st['anti']} antiparallel), {st['P']} arc moves, "
                      f"{st['R2']} R2, {st['R1']} R1, at most {low} crossings between the moves, {top} during a 4-move")
    for n, L in sorted(R.items()):
        M = Counter(x[0] for x in L); print(f"OK {n} crossings: {len(L)} knots; 4-moves {dict(sorted(M.items()))}; at most {max(x[3] for x in L)} crossings between the moves, {max(x[2] for x in L)} during a 4-move")
    print('OK', len(names), 'sequences, each ends at the diagram without crossings' + (', all 4-moves are antiparallel' if '--antiparallel' in sys.argv else ''))
