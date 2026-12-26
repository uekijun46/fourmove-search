"""The chain of the animation from the explicit moves of the paper.

    python3 build_explicit_chain.py      # writes explicit_frames.pkl

Input: results/explicit/fig8_2cable_moves.json and results/explicit/cable_picture.json (checked by check_steps.py).
Every diagram gets crossing labels that persist through the moves, and every Reidemeister move gets the labels of the
crossings that take part in it, so that the geometric realisation (anim_explicit.py) knows which arc moves.
Output: {'intro': step, 'steps': [27 steps]}; a step is a dict with
  'frames': list of (snapshot before the move, kind, data); 'end': the snapshot after the last move;
  a snapshot is (n, adj, labels); kind is '4move' (data = dart, dart, sign), 'R1', 'R2', 'R3' or 'R2+' (data = labels).
"""
import json, pickle
from check_steps import decode, code, rot, remove, check, r2, components
from record import isomorphism


def moves(D, kind):
    """like r1, r2, r3 of check_steps.py, but also returns the crossings of the move: (result, crossings, kept)"""
    n, adj = D
    if kind == 'R1':
        for c in range(n):
            for i in range(4):
                if adj[(c, i)] == (c, (i + 1) % 4):
                    E = remove(D, {c}, [((c, (i + 2) % 4), (c, (i + 3) % 4))])
                    if E is not None:
                        yield E, [c], [x for x in range(n) if x != c]
    elif kind == 'R2':
        for a in range(n):
            for i in range(4):
                s = (a, i); t = adj[s]
                if t[0] != a and a < t[0] and adj[rot(t, -1)] == rot(s, 1) and (s[1] - t[1]) % 2 == 0:
                    E = remove(D, {a, t[0]}, [(rot(s, 2), rot(t, 2)), (rot(s, 3), rot(t, 1))])
                    if E is not None:
                        yield E, [a, t[0]], [x for x in range(n) if x not in (a, t[0])]
    elif kind == 'R3':
        from check_steps import r3
        for a in range(n):
            for i in range(4):
                s0 = (a, i); s1 = rot(adj[s0], 1); s2 = rot(adj[s1], 1)
                tri = {s0[0], s1[0], s2[0]}
                if rot(adj[s2], 1) != s0 or len(tri) != 3 or a != min(tri):
                    continue
                if not any((p[1] - adj[p][1]) % 2 == 0 for p in (s0, s1, s2)):
                    continue
                f, inner, E = {}, set(), {}
                for p in (s0, s1, s2):
                    q = adj[p]; f[rot(p, 2)] = q; f[rot(q, 2)] = p; inner |= {p, q}
                for x, y in adj.items():
                    if x not in inner:
                        E[f.get(x, x)] = f.get(y, y)
                for p in (s0, s1, s2):
                    q = adj[p]; E[rot(p, 2)] = rot(q, 2); E[rot(q, 2)] = rot(p, 2)
                yield (n, E), sorted(tri), list(range(n))


class Chain:
    def __init__(self, D):
        self.cnt = D[0]
        self.cur = (D[0], D[1], list(range(1, D[0] + 1)))

    def fresh(self):
        self.cnt += 1
        return self.cnt

    def play(self, lines):
        frames = []
        for ln in lines:
            n, adj, lab = self.cur
            goal = decode(ln['after']); t = ln['type']
            if t == '4-move':
                raise ValueError
            if t == 'R2+':
                # the goal, with the labels of the present diagram on the crossings that stay
                for E, X, kept in moves(goal, 'R2'):
                    g = isomorphism(E, (n, adj))
                    if g is not None:
                        break
                else:
                    raise RuntimeError('R2+')
                new = [None] * goal[0]
                for k, x in enumerate(kept):
                    new[x] = lab[g((k, 0))[0]]
                for x in X:
                    new[x] = self.fresh()
                frames.append((self.cur, 'R2+', [new[x] for x in X]))
                self.cur = (goal[0], goal[1], new)
                continue
            for E, X, kept in moves((n, adj), t):
                if code(E) == code(goal):
                    break
            else:
                raise RuntimeError(t)
            frames.append((self.cur, t, [lab[x] for x in X]))
            self.cur = (E[0], E[1], [lab[x] for x in kept])
        return frames


def main():
    M = json.load(open('results/explicit/fig8_2cable_moves.json')); check(M)
    P = json.load(open('results/explicit/cable_picture.json')); check(P)
    ch = Chain(decode(P['start_diagram']))
    fr = ch.play(P['lines'])
    intro = {'frames': fr, 'end': ch.cur}
    L = M['lines']; at = [k for k, l in enumerate(L) if l['type'] == '4-move'] + [len(L)]
    from fm import insert_twist
    steps, ch, prev = [], None, None
    for a, b in zip(at, at[1:]):
        D = decode(L[a - 1]['after'])                       # D_i, in the numbering of the darts of the move
        if ch is None:
            ch = Chain(D)
        else:
            g = isomorphism(D, ch.cur[:2]); assert g is not None
            ch.cur = (D[0], D[1], [ch.cur[2][g((c, 0))[0]] for c in range(D[0])])
        d1, d2 = map(tuple, L[a]['darts']); s = L[a]['sign']
        fr = [(ch.cur, '4move', (d1, d2, s))]
        m, adj = insert_twist(D[0], D[1], d1, d2, s, 4)
        assert (m, adj) == decode(L[a]['after'])
        ch.cur = (m, adj, ch.cur[2] + [ch.fresh() for _ in range(4)])
        fr += ch.play(L[a + 1:b])
        steps.append({'frames': fr, 'end': ch.cur})
    assert ch.cur[0] == 0 and len(steps) == 27
    pickle.dump({'intro': intro, 'steps': steps}, open('explicit_frames.pkl', 'wb'))
    print('moves:', len(intro['frames']), '+', sum(len(s['frames']) for s in steps))


if __name__ == '__main__':
    main()
