"""The script of the animation from results/explicit/fig8_cable_21moves.txt (checked by rcheck.py).

    python3 build_chain21.py      # writes chain16.pkl

Every diagram is a snapshot (n, adj, labels) seen from the same side of the plane; labels persist through the moves.
A step (21 of them) is a dict: 'arcs': list of (snapshot before, 'PU-over'|'PU-under', labels of the crossings of the arc),
'twist': (snapshot before, labels of the k crossings of the twist region, k), 'end': snapshot after the 4-move.
'last': the final R1 moves."""
import pickle, sys
import rcheck as K


def beh(a):
    """the diagram seen from behind"""
    s = lambda d: d - d % 4 + (1 - d) % 4
    b = [0] * len(a)
    for d, p in enumerate(a):
        b[s(d)] = s(p)
    return b


def mapping(a, b, d0, e0, back=False):
    m, st = {}, [(d0, e0)]
    while st:
        d, e = st.pop()
        if isinstance(d, str) or isinstance(e, str) or d in m:
            continue
        for j in range(4):
            m[d - d % 4 + (d + j) % 4] = e - e % 4 + ((e - j) % 4 if back else (e + j) % 4)
        for j in range(4):
            x = d - d % 4 + j; st.append((a[x], b[m[x]]))
    return m


class Chain:
    def __init__(self, a):
        self.a, self.lab, self.flip = a, list(range(1, len(a) // 4 + 1)), False; self.cnt = len(self.lab)

    def fresh(self):
        self.cnt += 1; return self.cnt

    def snap(self):
        a = beh(self.a) if self.flip else self.a
        return len(a) // 4, {(d // 4, d % 4): (p // 4, p % 4) for d, p in enumerate(a)}, list(self.lab)

    def drop(self, rm):
        self.a = K.renumber(K.delete(self.a, rm)); self.lab = [l for c, l in enumerate(self.lab) if c not in rm]


def main(src='results/explicit/fig8_cable_21moves.txt'):
    L = [l.split() for l in open(src)]; L = [(w[0], list(map(int, w[1:]))) for w in L if w]
    ch = Chain(L[0][1][1:]); steps, arcs, last, i = [], [], [], 1
    while i < len(L):
        k, v = L[i]
        if k == 'I':
            if v[1:] or ch.a:
                b = v[1:]; hit = next((e, bk) for bk in (False, True) for e in range(len(b)) if K.match(ch.a, b, 0, e, bk) == len(b))
                m = mapping(ch.a, b, 0, *hit); new = [0] * (len(b) // 4)
                for d, e in m.items():
                    new[e // 4] = ch.lab[d // 4]
                ch.a, ch.lab = b, new; ch.flip ^= hit[1]
        elif k == 'P':
            s, m, t, q, n = v[:5]; b = v[5:]; x, y = K.cut(ch.a, s, m), K.cut(b, t, q); g = mapping(x, y, x['A'], y['A'])
            before = ch.snap(); rm, d = [], s
            for _ in range(m):
                rm.append(d // 4); d = ch.a[K.opp(d)]
            over = (s % 2 == 1) != ch.flip; new = [None] * n
            for d, e in g.items():
                new[e // 4] = ch.lab[d // 4]
            arcs.append((before, 'PU-over' if over else 'PU-under', [ch.lab[c] for c in rm]))
            ch.a, ch.lab = b, [ch.fresh() if l is None else l for l in new]
        elif k == 'M':
            before = ch.snap(); old = set(ch.lab); ch.a = K.insert4(ch.a, *v); ch.lab += [ch.fresh() for _ in range(4)]; tw = []
            while i + 1 < len(L) and L[i + 1][0] == 'R2' and len(tw) < 4:
                d = L[i + 1][1][0]; rm = {d // 4, K.nxt(ch.a, d) // 4}; ls = [ch.lab[c] for c in rm]
                o_ = [l for l in ls if l in old]
                if len(o_) != 1:
                    break
                n0, A0, L0 = before; c0 = L0.index(o_[0])              # the crossing has to form a bigon with the region found so far
                if tw and not any(sum(A0[(c0, j)][0] == L0.index(t) for j in range(4)) >= 2 for t in tw):
                    break
                tw += [l for l in ls if l in old]; ch.drop(rm); i += 1
            steps.append(dict(arcs=arcs, twist=(before, tw, len(tw)), end=ch.snap())); arcs = []
        else:
            before = ch.snap(); d = v[0]; rm = {d // 4} if k == 'R1' else {d // 4, K.nxt(ch.a, d) // 4}
            if k == 'R2' and any(w[0] == 'M' for w in L[i:]):          # an arc move with two crossings before and none after it
                e = K.nxt(ch.a, d); over = (d % 2 == 1) != ch.flip; arcs.append((before, 'PU-over' if over else 'PU-under', [ch.lab[c] for c in (d // 4, e // 4)]))
            else:
                last.append((before, k, [ch.lab[c] for c in rm]))
            ch.drop(rm)
        i += 1
    assert not ch.a and len(steps) == 16 and not arcs
    pickle.dump(dict(steps=steps, last=last, end=ch.snap()), open('chain16.pkl', 'wb'))
    for j, s in enumerate(steps, 1):
        print(j, [f"{a[1][3:]} {len(a[2])}" for a in s['arcs']], 'k', s['twist'][2], s['twist'][0][0], '->', s['end'][0], 'crossings')
    print('last', [(a[1]) for a in last])


if __name__ == '__main__':
    main()
