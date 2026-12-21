"""Figures of the paper: the diagrams D_1..D_27 drawn in the classical style.

Each strand is one stroke of constant width; at a crossing the under strand has a gap.
The two edges of the next 4-move are drawn in red with the same stroke, from crossing to crossing.

    python3 paper_fig.py            # reads paper_geoms.pkl, writes atlas_cells.pdf (27 pages) and d1.pdf
"""
import math, pickle, sys
import numpy as np
import cairocffi as cairo
from geom import extract, cumlen

INK = (0.07, 0.08, 0.09)
RED = (0.84, 0.10, 0.08)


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
    for a, b in ivs:
        cuts.add(a % total); cuts.add(b % total)
    cuts = sorted(cuts)
    pieces = []     # (a, b, is_red)
    m = len(cuts)
    for k in range(m):
        a, b = cuts[k], cuts[(k + 1) % m]
        mid = (a + ((b - a) % total) / 2) % total
        if any(inside(mid, g0, g1, total) for g0, g1 in gaps):
            continue
        red = any(inside(mid, i0, i1, total) for i0, i1 in ivs)
        if pieces and pieces[-1][2] == red and abs(pieces[-1][1] - a) < 1e-12:
            pieces[-1] = (pieces[-1][0], b, red)
        else:
            pieces.append((a, b, red))
    # the first and the last piece may be one piece across arclength 0
    if len(pieces) > 1 and pieces[0][2] == pieces[-1][2] and abs((pieces[-1][1] - pieces[0][0]) % total) < 1e-12:
        pieces[0] = (pieces[-1][0], pieces[0][1], pieces[0][2]); pieces.pop()
    ctx.set_line_join(cairo.LINE_JOIN_ROUND)
    ctx.set_line_cap(cairo.LINE_CAP_BUTT)
    for want_red in (False, True):
        for a, b, red in pieces:
            if red != want_red:
                continue
            pts = T(sub_arc(P, S, total, a, b))
            ctx.set_source_rgb(*(RED if red else INK))
            ctx.set_line_width(lw * (red_scale if red else 1.0))
            ctx.move_to(*pts[0])
            for p in pts[1:]:
                ctx.line_to(*p)
            ctx.stroke()
    return ex['n']


if __name__ == '__main__':
    geoms = pickle.load(open('paper_geoms.pkl', 'rb'))
    w, h = 100, 94
    surf = cairo.PDFSurface('atlas_cells.pdf', w, h); ctx = cairo.Context(surf)
    for k, (P, z, ivs) in enumerate(geoms):
        n = draw_diagram(ctx, P, z, ivs, (3, 3, w - 3, h - 3), 1.0, red_scale=1.25)
        ctx.show_page()
    surf.finish()
    P, z, ivs = geoms[0]
    surf = cairo.PDFSurface('d1.pdf', 300, 240); ctx = cairo.Context(surf)
    draw_diagram(ctx, P, z, ivs, (6, 6, 294, 234), 2.4, red_scale=1.15)
    surf.finish(); print('done', len(geoms))
