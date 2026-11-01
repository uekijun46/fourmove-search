"""Rebuild the 27-move chain with every elementary move recorded.

Output chain_frames.pkl: list of steps; each step is a dict with
  'frames': list of frames (snap, kind, hl) where snap=(n, adj, labels) is the
            diagram BEFORE the move `kind`, and hl lists the labels involved;
            the first frame is the 4-move, kind='4move', hl=(dart1, dart2, sign)
  'end':    the diagram after the last frame (isomorphic to the next certificate diagram)
"""
import json, time, itertools, pickle, sys
from record import *
from fm import insert_twist
from kbeam import kkey

C = json.load(open('cert_fig8_2cable.json'))
def dec(e): return e["n"], {(c, i): (d, j) for c, i, d, j in e["adj"]}
ST = C["steps"]


def relabel_snap(sn, f):
    n, adj, labels = sn
    return n, adj, [f(l) for l in labels]


def reverse_frames(tframes, Yt, Y_ours, fresh):
    """tframes: forward frames simplifying the target T0 -> Yt (target labels).
    Returns frames going Y_ours -> ... -> T0 in our labels, and the final snap."""
    phi = isomorphism(Yt, Y_ours)
    cmap = {}
    for c in range(Yt[0]):
        d, _ = phi((c, 0))
        cmap[Yt[2][c]] = Y_ours[2][d]
    def lab(l):
        if l not in cmap:
            cmap[l] = fresh()
        return cmap[l]
    states = [f[0] for f in tframes] + [Yt]      # S_0 = T0, ..., S_k = Yt
    out = []
    for j in range(len(tframes) - 1, -1, -1):
        kind, hl, extra = tframes[j][1]
        after = states[j + 1]
        if kind in ('R1', 'R2'):
            out.append((relabel_snap(after, lab), 'inv-' + kind, []))
        elif kind == 'R3':
            out.append((relabel_snap(after, lab), 'R3', [lab(l) for l in hl]))
        else:  # pickup: in the reverse direction, the new arc is picked up again
            out.append((relabel_snap(after, lab), kind, [lab(l) for l in (extra or [])]))
    # the first state (T0) relabeled; for the PU case the reverse "picked up" arc is the
    # arc that existed in S_j, whose labels appear as new crossings in S_j automatically
    first = relabel_snap(states[0], lab)
    # Replace the frames' snapshots by the already relabeled ones (same lab function)
    return out, first


def same_knot(A, B):
    from vlib import same
    from fm import diag_to_link
    return same(diag_to_link(A[0], A[1]).exterior(), diag_to_link(B[0], B[1]).exterior()) in ('isometric', 'covers agree')


def search_move(cur, i):
    """a 4-move on cur whose result is the knot of the certificate diagram D_{i+2}
    (the knot after certificate move i+1)."""
    from fm import faces, simplify, diag_to_link
    from orientcheck import orient_ok
    n, adj, _ = cur
    target = dec(ST[i + 1]["D"]) if i + 1 < len(ST) else None
    if target is None:
        for f in faces(n, adj):
            for x in range(len(f)):
                for y in range(x + 1, len(f)):
                    for s in (1, -1):
                        r = insert_twist(n, adj, f[x], f[y], s, 4)
                        if r is not None and simplify(*r)[0] == 0:
                            return f[x], f[y], s
        raise RuntimeError('last step: no unknotting move found')
    tkey = kkey(*target)
    cands = []
    for f in faces(n, adj):
        for x in range(len(f)):
            for y in range(x + 1, len(f)):
                for s in (1, -1):
                    r = insert_twist(n, adj, f[x], f[y], s, 4)
                    if r is None:
                        continue
                    k, b = simplify(*r, mode='level')
                    if kkey(k, b) == tkey:
                        cands.append((k, f[x], f[y], s, r))
    cands.sort(key=lambda c: c[0])
    for k, a1, a2, s, r in cands:
        if orient_ok(diag_to_link(*r).exterior(), diag_to_link(*target).exterior()) == 'orientation-preserving':
            return a1, a2, s
    raise RuntimeError(f'step {i+1}: no move on the current diagram reaches the next knot')


def build():
    steps = []
    cur = dec(ST[0]["D"]); cur = (cur[0], cur[1], list(range(1, cur[0] + 1)))
    for i, st in enumerate(ST):
        t0 = time.time()
        D = dec(st["D"])
        inv = isomorphism(D, cur)
        n, adj, _ = cur
        how = 'transported'
        if inv is not None:
            d1, d2, s = st["move"]
            m1, m2 = inv(tuple(d1)), inv(tuple(d2))
        else:
            m1, m2, s = search_move(cur, i)
            how = 'searched'
        labels = list(range(1, n + 1))           # relabel 1..n at the start of each step
        cnt = itertools.count(n + 1)
        fresh = lambda: next(cnt)
        frames = [((n, adj, labels), '4move', (m1, m2, s))]
        m, a = insert_twist(n, adj, m1, m2, s, 4)
        Dp = (m, a, labels + [fresh() for _ in range(4)])
        L = link_from(*Dp)
        frames += [(f[0], f[1][0], f[1][1] if f[1][0] != 'PU' else f[1][1]) for f in recorded_simplify(L, fresh)]
        note = ''
        if i + 1 < len(ST):
            target = dec(ST[i + 1]["D"])
            if isomorphism(snap(L), target) is None:
                T = link_from(target[0], target[1], ['t%d' % k for k in range(target[0])])
                tframes = recorded_simplify(T, lambda: 't' + str(next(cnt)))
                Yt = snap(T)
                path = None
                for up, dep in ((False, 4), (True, 4), (True, 6)):
                    path = connect(L.copy(), Yt, fresh, max_depth=dep, use_pickups=up)
                    if path is not None:
                        break
                if path is None:
                    end = snap(L)
                    note = '(not connected; next move will be searched)'
                    keys = {kkey(f[0][0], f[0][1]) for f in frames}
                    print(f"step {i+1:2d}: {n:2d} -> {m:2d} -> {end[0]:2d} crossings; {len(frames)} frames {[f[1] for f in frames[1:]]} {note} [{how}]", flush=True)
                    steps.append(dict(frames=frames, end=end))
                    cur = end
                    continue
                for mv, before, N in path:
                    frames.append((before, mv[0], sorted({l for l, _ in mv[1]})))
                if path:
                    L = path[-1][2]
                Y_ours = snap(L)
                rev, first = reverse_frames(tframes, Yt, Y_ours, fresh)
                frames += rev
                end = first
                note = f'(connected: {len(path)} moves; reversed {len(rev)} moves)'
            else:
                end = snap(L)
            assert isomorphism(end, target) is not None or same_knot(end, target)
        else:
            end = snap(L)
            assert end[0] == 0
        keys = {kkey(f[0][0], f[0][1]) for f in frames} | ({kkey(end[0], end[1])} if end[0] else set())
        print(f"step {i+1:2d}: {n:2d} -> {m:2d} -> {end[0]:2d} crossings; {len(frames)} frames {[f[1] for f in frames[1:]]} {note} [{how}]; knot keys: {len(keys)}; {time.time()-t0:.1f}s", flush=True)
        steps.append(dict(frames=frames, end=end))
        cur = end
    pickle.dump(steps, open('chain_frames.pkl', 'wb'))
    print("total frames:", sum(len(s['frames']) for s in steps))


if __name__ == '__main__':
    build()
