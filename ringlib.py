"""Closed braids with a ring: the link (closure of a braid) + (an unknotted circle c around strands a..b at the start).

Twisting along c (Dehn surgery -1/n on c) inserts the n-th power of the full twist on the strands a..b.  For the
(2,q)-cables of 3-braids this gives, e.g.,
    C_{2,q}(5_2) = 4-moves = twist^2 along c of ( C_{2,q}(4_1) with c around the four strands of a doubled crossing ),
because X^{-1} Delta^4 = X^3 sigma_1^4 sigma_3^4 in B_4 (X = s2 s1 s3 s2, the doubled crossing).

ring_braid_diagram(word, n, a, b) returns (n_crossings, adj) in the fm.py format, and the set of darts on c.
"""
from fm import diag_to_link

# slots of a braid crossing (compass positions BL, BR, TR, TL), ccw; slots 0, 2 = under strand
POS_A = {'BL': 0, 'BR': 1, 'TR': 2, 'TL': 3}     # under strand BL -> TR
POS_B = {'BR': 0, 'TR': 1, 'TL': 2, 'BL': 3}     # under strand BR -> TL


def ring_braid_diagram(word, nstr, ring=None, sign_conv=-1):
    """word: list of +-i (1 <= i < nstr), read bottom to top.  ring = (a, b) (1-based strand positions, a < b): a
    circle c below the first letter around the strands a..b, its lower arc over the strands, its upper arc under them.
    Returns (n, adj, ring_darts)."""
    adj = {}
    cnt = [0]

    def new():
        cnt[0] += 1
        return cnt[0] - 1

    def link(x, y):
        adj[x] = y; adj[y] = x
    bottom = {}          # position -> first dart (where the strand starts, to be closed up)
    cur = {}             # position -> open dart at the current top of the strand
    ring_darts = set()

    def attach(p, dart_in, dart_out):
        if p in cur:
            link(cur[p], dart_in)
        else:
            bottom[p] = dart_in
        cur[p] = dart_out
    if ring:
        a, b = ring
        # lower arc: from the left end to the right end, over the strands a..b
        lower = []
        for p in range(a, b + 1):
            c = new()
            # vertical strand under: slots 0 = S (strand in), 1 = E, 2 = N (strand out), 3 = W
            attach(p, (c, 0), (c, 2))
            lower.append(c)
        upper = []
        for p in range(a, b + 1):
            c = new()
            # vertical strand over, ring under: 0 = W, 1 = S (strand in), 2 = E, 3 = N (strand out)
            attach(p, (c, 1), (c, 3))
            upper.append(c)
        # ring: lower arc left to right (W -> E slots 3 -> 1), upper arc (W 0, E 2)
        for k in range(len(lower) - 1):
            link((lower[k], 1), (lower[k + 1], 3))
            link((upper[k], 2), (upper[k + 1], 0))
        link((lower[-1], 1), (upper[-1], 2))          # right end
        link((upper[0], 0), (lower[0], 3))            # left end
        for c in lower + upper:
            for s in range(4):
                pass
        ring_darts = {(c, s) for c in lower for s in (1, 3)} | {(c, s) for c in upper for s in (0, 2)}
    for g in word:
        i = abs(g)
        c = new()
        pos = POS_A if (g > 0) == (sign_conv > 0) else POS_B
        # strand at position i goes BL -> TR, strand at i+1 goes BR -> TL
        p_in_l, p_in_r = cur.get(i), cur.get(i + 1)
        attach(i, (c, pos['BL']), (c, pos['TR']))
        attach(i + 1, (c, pos['BR']), (c, pos['TL']))
        cur[i], cur[i + 1] = (c, pos['TL']), (c, pos['TR'])   # strands swap positions
    for p in range(1, nstr + 1):
        if p in cur:
            link(cur[p], bottom[p])
    return cnt[0], adj, ring_darts


def components(n, adj):
    """List of components, each a set of darts (crossing, slot); a strand passes from slot i to slot i+2."""
    seen, comps = set(), []
    for c in range(n):
        for s in range(4):
            if (c, s) in seen:
                continue
            comp = set()
            d = (c, s)
            while d not in comp:
                comp.add(d)
                e = adj[d]
                comp.add(e)
                d = (e[0], (e[1] + 2) % 4)
            # also the reverse direction is the same strand set
            seen |= comp
            comps.append(comp)
    # merge strand sets that share a crossing slot pair (i, i+2) -- each set above is a full strand already
    return comps
