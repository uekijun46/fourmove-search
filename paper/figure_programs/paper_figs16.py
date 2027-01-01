"""Figures of the paper on the sequence of 16 four-moves: ju_4move_fig_cells.pdf (16 pages), ju_4move_fig_move1.pdf.

    python3 paper_figs16.py        # reads geoms16.pkl (geoms16.py) and the motion f16raw (anim21.py)

The two strands of a twist region are drawn in red and blue; at a crossing the under strand has a gap."""
import math, os, pickle, sys
sys.path[:0] = [os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', d) for d in ('earlier_versions/animation_second_sequence', 'earlier_versions')]
import numpy as np
import cairocffi as cairo
from geom import extract, cumlen, zprofile

INK = (0.07, 0.08, 0.09)
RED = (0.84, 0.10, 0.08)
COL = {1: RED, 2: (0.05, 0.32, 0.80)}


def sub_arc(P, S, total, a, b):
    """points of the closed polyline P from arclength a forward to arclength b (b may be smaller than a)."""
    N = len(P); Pc = np.vstack([P, P[:1]])
    a %= total; b %= total
    if b <= a:
        b += total
    def at(s):
        s %= total
        i = min(int(np.searchsorted(S, s, side='right')) - 1, N - 1)
        t = (s - S[i]) / max(S[i + 1] - S[i], 1e-15)
        return Pc[i] * (1 - t) + Pc[i + 1] * t
    pts = [at(a)]
    # vertices strictly between a and b
    for lap in (0, 1):
        for i in range(N):
            s = S[i] + lap * total
            if a < s < b:
                pts.append(P[i])
    pts.append(at(b))
    return np.array(pts)


def inside(s, a, b, total):
    """is s in the forward interval [a, b] of the circle of length total"""
    return ((s - a) % total) <= ((b - a) % total)


def draw_diagram(ctx, P, z, ivs, box, lw, red_scale=1.0, clear=1.05):
    """draw the diagram inside box = (x0, y0, x1, y1); lw in device units."""
    x0, y0, x1, y1 = box
    lo, hi = P.min(0), P.max(0)
    sc = min((x1 - x0 - 2 * lw) / (hi[0] - lo[0]), (y1 - y0 - 2 * lw) / (hi[1] - lo[1]))
    cen = (lo + hi) / 2; cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    def T(Q):
        Q = (np.asarray(Q) - cen) * sc
        return np.stack([cx + Q[:, 0], cy - Q[:, 1]], 1)
    ex = extract(P, z)
    S, L = cumlen(P); total = ex['total']
    D = np.roll(P, -1, axis=0) - P
    tang = {(c, kind): D[i] / np.linalg.norm(D[i]) for s, c, kind, i, t in ex['passes']}
    # gaps of the under strands, in arclength
    gaps = []
    for s, c, kind, i, t in ex['passes']:
        if kind != 'under':
            continue
        u, o = tang[(c, 'under')], tang[(c, 'over')]
        sin = max(abs(u[0] * o[1] - u[1] * o[0]), 0.45)
        half = (0.5 + clear) * lw / sc / sin
        gaps.append((s - half, s + half))
    cuts = set()
    for a, b in gaps:
        cuts.add(a % total); cuts.add(b % total)
    for a, b, _ in ivs:
        cuts.add(a % total); cuts.add(b % total)
    cuts = sorted(cuts)
    pieces = []     # (a, b, is_red)
    m = len(cuts)
    for k in range(m):
        a, b = cuts[k], cuts[(k + 1) % m]
        mid = (a + ((b - a) % total) / 2) % total
        if any(inside(mid, g0, g1, total) for g0, g1 in gaps):
            continue
        red = next((c_ for i0, i1, c_ in ivs if inside(mid, i0, i1, total)), 0)
        if pieces and pieces[-1][2] == red and abs(pieces[-1][1] - a) < 1e-12:
            pieces[-1] = (pieces[-1][0], b, red)
        else:
            pieces.append((a, b, red))
    # the first and the last piece may be one piece across arclength 0
    if len(pieces) > 1 and pieces[0][2] == pieces[-1][2] and abs((pieces[-1][1] - pieces[0][0]) % total) < 1e-12:
        pieces[0] = (pieces[-1][0], pieces[0][1], pieces[0][2]); pieces.pop()
    ctx.set_line_join(cairo.LINE_JOIN_ROUND)
    ctx.set_line_cap(cairo.LINE_CAP_BUTT)
    for want_red in (0, 1, 2):
        for a, b, red in pieces:
            if red != want_red:
                continue
            pts = T(sub_arc(P, S, total, a, b))
            ctx.set_source_rgb(*(COL[red] if red else INK))
            ctx.set_line_width(lw * (red_scale if red else 1.0))
            ctx.move_to(*pts[0])
            for p in pts[1:]:
                ctx.line_to(*p)
            ctx.stroke()
    return ex['n']




MOVIE = os.environ.get('FRAMES', 'f16raw')        # the folder of the motion written by anim21.py


def pic(name, w, h, items, lw):
    """items: (P, z, intervals, box, line width factor); an item may also be a function of the context"""
    surf = cairo.PDFSurface(name, w, h); ctx = cairo.Context(surf)
    for it in items:
        if callable(it):
            it(ctx)
        else:
            P, z, iv, box, f = it; draw_diagram(ctx, P, z, iv, box, lw * f, red_scale=1.35)
    surf.finish()


def arrow(x0, x1, y):
    def f(ctx):
        ctx.set_source_rgb(*INK); ctx.set_line_width(1.1); ctx.move_to(x0, y); ctx.line_to(x1, y); ctx.stroke()
        ctx.move_to(x1, y); ctx.line_to(x1 - 5, y - 2.6); ctx.line_to(x1 - 5, y + 2.6); ctx.close_path(); ctx.fill()
    return f


def ring(P, box, c, r, lw):
    lo, hi = P.min(0), P.max(0); x0, y0, x1, y1 = box; sc = min((x1 - x0 - 2 * lw) / (hi[0] - lo[0]), (y1 - y0 - 2 * lw) / (hi[1] - lo[1])); q = (np.asarray(c) - (lo + hi) / 2) * sc
    def f(ctx):
        ctx.set_source_rgb(0.35, 0.35, 0.35); ctx.set_line_width(0.7); ctx.new_path(); ctx.arc((x0 + x1) / 2 + q[0], (y0 + y1) / 2 - q[1], r, 0, 2 * math.pi); ctx.stroke()
    return f


def mask_ivs(P, m, col):
    """intervals of arclength on which the mask of the segments is true"""
    S = cumlen(P)[0]; n = len(P); st = [i for i in range(n) if m[i] and not m[i - 1]]; out = []
    for i in st:
        j = i
        while m[j % n]:
            j += 1
        out.append((S[i], S[j % n], col))
    return out


def main():
    G = pickle.load(open('geoms16.pkl', 'rb')); w, h = 100, 94; surf = cairo.PDFSurface('ju_4move_fig_cells.pdf', w, h); ctx = cairo.Context(surf)
    for P, z, iv in G:
        draw_diagram(ctx, P, z, [(a, b, c) for (a, b), c in zip(iv, (1, 2))], (3, 3, w - 3, h - 3), 1.0, red_scale=1.4); ctx.show_page()
    surf.finish()
    un = lambda b, n: np.unpackbits(b, count=n).astype(bool)
    f = lambda r: (r['P'].astype(float), r['z'].astype(float))
    # the first 4-move (part 1) and the first arc move (part 3)
    R = pickle.load(open(MOVIE + '/part_01.pkl', 'rb')); X = [r for r in R if r.get('marks')]; x0 = next(r for r in X if 'z2' not in r); x1 = X[-1]
    P0, z0 = f(x0); h1 = un(x0['hl'], len(P0)); h2 = un(x0['hl2'], len(P0)); iv = mask_ivs(P0, h1 & ~h2, 1) + mask_ivs(P0, h2, 2); P1, z1 = f(x1)
    R = pickle.load(open(MOVIE + '/part_03.pkl', 'rb')); T = [r for r in R if r['tint'] is not None]; a = T[0]
    Pa, za = f(a); ha = un(a['hl'], len(Pa))
    # the end of the first arc move: the last tinted frame before the tint disappears
    i0 = next(j for j, r in enumerate(R) if r['tint'] is not None); i1 = i0
    while i1 + 1 < len(R) and R[i1 + 1]['tint'] is not None: i1 += 1
    e = R[i1]; Pe, ze = f(e); he = un(e['hl'], len(Pe)); print('arc move frames', i0, i1, extract(Pa, za)['n'], extract(Pe, ze)['n'], ha.sum(), he.sum())
    b = [(4 + 119 * i + (8 if i > 1 else 0), 4, 104 + 119 * i + (8 if i > 1 else 0), 112) for i in range(4)]; m = 58
    pic('ju_4move_fig_move1.pdf', 476, 116, [(P0, z0, iv, b[0], 1), arrow(106, 121, m), (P1, z1, iv, b[1], 1), (Pa, za, mask_ivs(Pa, ha, 1), b[2], 1), arrow(352, 367, m), (Pe, ze, mask_ivs(Pe, he, 1), b[3], 1)], 1.25)


if __name__ == '__main__':
    main()
