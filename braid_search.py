"""4-moves on closed braids: simulated annealing on braid words, aiming at a closed 3-braid.

usage: python3 braid_search.py WORD [--hours 1] [--seed 1] [--out work/braid] [--tag TAG] [--T 2.0]
       WORD: comma-separated braid word (e.g. the cable of a knot from cables.cable), or 'cable:5_2:Q' for the
       (2,Q)-cable of a 3-braid word of 5_2 (KNOTS below).

A closed 3-braid is 4-move trivial (Przytycki), so it suffices to reach a word in B_3.  The state is a braid word w
in B_n.  Moves that do not change the closed braid as a link: free cancellation, commutation, the braid relations
(in all six sign patterns), cyclic permutation (conjugation), exchange moves, and destabilization (sigma_{n-1} or
sigma_1 occurring exactly once).  4-moves: replace a letter s by s^-3, three equal letters s s s by s^-1, or insert
s^{+-4} (4 half twists between two adjacent strands of the braid diagram).
Energy: 1000 n + 10 (fewest occurrences of the top or bottom generator) + length; annealing at temperature T on the
4-moves (Reidemeister-type moves that do not increase the length are always accepted).
Every accepted 4-move is logged with the word before it, so a solution is a list of words
w_0, ..., w_m with w_{j+1} obtained from w_j by one 4-move followed by link isotopies; <out>/<tag>.sol.
"""
import argparse, math, os, random, sys, time

KNOTS = {'5_2': [1, 1, 1, 2, -1, 2], '4_1': [1, -2, 1, -2], '3_1': [1, 1, 1], '5_1': [1, 1, 1, 1, 1],
         '6_1': [1, 1, 2, -1, -3, 2, -3]}

REL = {(1, 1, 1): (1, 1, 1), (-1, -1, -1): (-1, -1, -1), (1, 1, -1): (-1, 1, 1), (-1, 1, 1): (1, 1, -1),
       (1, -1, -1): (-1, -1, 1), (-1, -1, 1): (1, -1, -1)}
# (a, b, c): s_i^a s_j^b s_i^c = s_j^a' s_i^b' s_j^c' with (a', b', c') = REL[(a, b, c)], |i - j| = 1


def sgn(x):
    return 1 if x > 0 else -1


def reduce_free(w):
    out = []
    for x in w:
        if out and out[-1] == -x:
            out.pop()
        else:
            out.append(x)
    while len(out) >= 2 and out[0] == -out[-1]:
        out = out[1:-1]
    return out


def cable_word(word, q):
    def double(word):
        out = []
        for g in word:
            i = abs(g)
            blk = [2 * i, 2 * i - 1, 2 * i + 1, 2 * i]
            out += blk if g > 0 else [-x for x in reversed(blk)]
        return out
    e = sum(sgn(x) for x in word)
    k = q - 2 * e
    return double(word) + ([1] * k if k > 0 else [-1] * (-k))


class State:
    def __init__(self, w, n):
        self.w = reduce_free(list(w))
        self.n = n
        self.destab()

    def counts(self):
        top = sum(1 for x in self.w if abs(x) == self.n - 1)
        bot = sum(1 for x in self.w if abs(x) == 1)
        return top, bot

    def energy(self):
        t, b = self.counts()
        return 1000 * self.n + 10 * min(t, b) + len(self.w)

    def destab(self):
        changed = True
        while changed and self.n > 1:
            changed = False
            w = self.w
            if not w:
                self.n = 1
                return
            mx = max(abs(x) for x in w)
            if mx < self.n - 1:                       # a split component would be a link; knots never do this
                self.n = mx + 1
            top = [k for k, x in enumerate(w) if abs(x) == self.n - 1]
            if len(top) == 1:
                del w[top[0]]
                self.n -= 1
                self.w = reduce_free(w)
                changed = True
                continue
            bot = [k for k, x in enumerate(w) if abs(x) == 1]
            if len(bot) == 1 and self.n > 2:
                del w[bot[0]]
                self.w = reduce_free([sgn(x) * (abs(x) - 1) for x in w])
                self.n -= 1
                changed = True


def random_isotopy(st, rng):
    """One random move that does not change the closed braid; returns True if the word changed."""
    w = st.w
    L = len(w)
    if L < 2:
        return False
    r = rng.random()
    if r < 0.05:
        k = rng.randrange(L)
        st.w = w[k:] + w[:k]
        return True
    p = rng.randrange(L)
    if r < 0.45:
        a, b = w[p], w[(p + 1) % L]
        if abs(abs(a) - abs(b)) >= 2:
            w[p], w[(p + 1) % L] = b, a
            return True
        return False
    if r < 0.95:
        if L < 3:
            return False
        idx = [p, (p + 1) % L, (p + 2) % L]
        a, b, c = (w[i] for i in idx)
        if abs(a) == abs(c) and abs(abs(a) - abs(b)) == 1:
            key = (sgn(a), sgn(b), sgn(c))
            if key in REL:
                i, j = abs(a), abs(b)
                na, nb, nc = REL[key]
                w[idx[0]], w[idx[1]], w[idx[2]] = na * j, nb * i, nc * j
                return True
        return False
    # exchange move with the top generator, when it occurs exactly twice with opposite signs
    top = [k for k, x in enumerate(w) if abs(x) == st.n - 1]
    if len(top) == 2 and w[top[0]] == -w[top[1]]:
        w[top[0]], w[top[1]] = -w[top[0]], -w[top[1]]
        return True
    return False


def four_move(st, rng):
    """A random 4-move; returns a description."""
    w = st.w
    L = len(w)
    r = rng.random()
    if L and r < 0.5:
        p = rng.randrange(L)
        g = w[p]
        if L >= 3 and w[(p + 1) % L] == g and w[(p + 2) % L] == g and rng.random() < 0.7:
            idx = sorted({p, (p + 1) % L, (p + 2) % L})
            for k in reversed(idx):
                del w[k]
            w.insert(min(idx[0], len(w)), -g)
            return f'{g}^3 -> {-g} at {p}'
        w[p:p + 1] = [-g, -g, -g]
        return f'{g} -> {-g}^3 at {p}'
    i = rng.randrange(1, st.n)
    s = rng.choice((1, -1))
    p = rng.randrange(L + 1)
    w[p:p] = [s * i] * 4
    return f'insert {s * i}^4 at {p}'


def run(w, n, a, log):
    rng = random.Random(a.seed)
    st = State(w, n)
    t0 = time.time()
    E = st.energy()
    best = (E, list(st.w), st.n)
    hist = [(list(st.w), st.n, 'start')]
    log(f'start n {st.n} len {len(st.w)} counts {st.counts()} E {E}')
    it = 0
    lastlog = t0
    while time.time() - t0 < a.hours * 3600:
        it += 1
        for _ in range(rng.randrange(1, 30)):
            random_isotopy(st, rng)
        st.w = reduce_free(st.w)
        st.destab()
        E1 = st.energy()
        if rng.random() < a.p4:
            save = (list(st.w), st.n)
            desc = four_move(st, rng)
            st.w = reduce_free(st.w)
            st.destab()
            E2 = st.energy()
            if E2 <= E1 or rng.random() < math.exp(-(E2 - E1) / a.T):
                hist.append((save[0], save[1], desc))
                E1 = E2
            else:
                st.w, st.n = save
        if E1 < best[0]:
            best = (E1, list(st.w), st.n)
            log(f'[{time.time() - t0:6.0f}s it {it}] best n {st.n} len {len(st.w)} counts {st.counts()} '
                f'4-moves {len(hist) - 1}')
            if st.n <= 3:
                return st, hist, best
        if len(st.w) > a.maxlen:                    # restart from the best state
            st = State(best[1], best[2])
        if time.time() - lastlog > 300:
            lastlog = time.time()
            log(f'[{time.time() - t0:6.0f}s it {it}] now n {st.n} len {len(st.w)} best n {best[2]} len {len(best[1])}')
    return st, hist, best


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('word')
    ap.add_argument('--hours', type=float, default=1)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--T', type=float, default=2.0)
    ap.add_argument('--p4', type=float, default=0.3)
    ap.add_argument('--maxlen', type=int, default=120)
    ap.add_argument('--out', default='work/braid')
    ap.add_argument('--tag', default='')
    a = ap.parse_args()
    if a.word.startswith('cable:'):
        _, K, q = a.word.split(':')
        w = cable_word(KNOTS[K], int(q))
    else:
        w = [int(x) for x in a.word.split(',')]
    n = max(abs(x) for x in w) + 1
    a.tag = a.tag or (a.word.replace(':', '_') + f'_s{a.seed}')
    os.makedirs(a.out, exist_ok=True)
    lf = open(os.path.join(a.out, a.tag + '.log'), 'a')

    def log(s):
        print(s, flush=True); lf.write(s + '\n'); lf.flush()
    st, hist, best = run(w, n, a, log)
    if best[2] <= 3:
        log(f'reached a {best[2]}-braid: {best[1]} after {len(hist) - 1} 4-moves')
        with open(os.path.join(a.out, a.tag + '.sol'), 'w') as f:
            for x in hist:
                f.write(repr(x) + '\n')
            f.write(repr((best[1], best[2], 'end')) + '\n')
    else:
        log(f'not reached; best n {best[2]} len {len(best[1])}')


if __name__ == '__main__':
    main()
