"""Figures of the paper on the sequence of 21 four-moves: atlas_cells.pdf (21 pages), ju_4move_fig_cable.pdf (the figure of the current paper), move1.pdf, profile.pdf.

    python3 paper_figs21.py        # reads geoms21.pkl (geoms21.py), rows21.pkl (data21.py) and the frames of the animation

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




MOVIE = os.environ.get('FRAMES', '../../earlier_versions/animation_second_sequence/w21')        # the folder of the motion written by anim21.py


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
    G = pickle.load(open('geoms21.pkl', 'rb')); w, h = 100, 94; surf = cairo.PDFSurface('atlas_cells.pdf', w, h); ctx = cairo.Context(surf)
    for P, z, iv in G:
        draw_diagram(ctx, P, z, [(a, b, c) for (a, b), c in zip(iv, (1, 2))], (3, 3, w - 3, h - 3), 1.0, red_scale=1.4); ctx.show_page()
    surf.finish()
    un = lambda b, n: np.unpackbits(b, count=n).astype(bool)
    # the figure-eight knot, its double, D_1 (the introduction of the animation)
    R = pickle.load(open(MOVIE + '/part_00.pkl', 'rb')); R = [r for r in R if not r.get('explain') and 'blend' not in r]
    f = lambda r: (r['P'].astype(float), r['z'].astype(float)); n4 = [r for r in R if extract(*f(r))['n'] == 4]; mk = [r for r in R if r.get('mark') is not None][40]; last = R[-1]
    b = [(4 + 160 * i, 4, 146 + 160 * i, 146) for i in range(3)]
    pic('ju_4move_fig_cable.pdf', 474, 150, [(*f(n4[0]), [], b[0], 1.0), (*f(mk), [], b[1], 0.62), ring(f(mk)[0], b[1], mk['mark'][0], 7.5, 1.6 * 0.62), (*f(last), [], b[2], 1.0)], 1.6)
    # the first arc move and the first 4-move
    R = pickle.load(open(MOVIE + '/part_01.pkl', 'rb')); a = R[0]; Pa, za = f(a); ha = un(a['hl'], len(Pa))
    T = [r for r in R if r['tint'] is not None]; e = T[-1]; Pe, ze = f(e); he = un(e['hl'], len(Pe)); X = [r for r in R if r.get('marks')]; x0 = next(r for r in X if 'z2' not in r); x1 = X[-1]
    zc = zprofile(Pe, extract(Pe, ze)['passes'], extract(Pe, ze)['total'])
    P0, z0 = f(x0); h1 = un(x0['hl'], len(P0)); h2 = un(x0['hl2'], len(P0)); iv = mask_ivs(P0, h1 & ~h2, 1) + mask_ivs(P0, h2, 2); P1, z1 = f(x1)
    b = [(4 + 158 * i, 4, 136 + 158 * i, 146) for i in range(3)]
    pic('move1.pdf', 456, 150, [(Pa, za, mask_ivs(Pa, ha, 1), b[0], 1), arrow(139, 157, 75), (P0, z0, iv, b[1], 1), arrow(297, 315, 75), (P1, z1, iv, b[2], 1)], 1.5)
    # crossings and volume
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 9, 'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix', 'pdf.fonttype': 42})
    rows = pickle.load(open('rows21.pkl', 'rb')); i = [r['i'] for r in rows] + [22]; n = [r['n'] for r in rows] + [0]; v = [2.030 if r['i'] == 1 else r['vol'] for r in rows] + [0]
    fig, ax = plt.subplots(2, 1, figsize=(6.0, 3.5), sharex=True, gridspec_kw=dict(hspace=0.10))
    for A_, y, lab in ((ax[0], n, 'crossings of $E_i$'), (ax[1], v, 'hyperbolic volume')):
        A_.axvspan(1.5, 13.5, color='0.92', lw=0); A_.plot(i, y, color='0.45', lw=0.9, zorder=1)
        for t, mkr, fc, nm in (('anti', 'o', '#0D52CC', 'antiparallel'), ('par', 's', 'white', 'parallel')):
            k = [j for j, r in enumerate(rows) if r['typ'] == t]; A_.scatter([i[j] for j in k], [y[j] for j in k], marker=mkr, s=24, facecolor=fc, edgecolor='#0D52CC', lw=1.0, zorder=2, label=nm)
        A_.scatter([22], [0], marker='x', s=26, color='0.2', zorder=2); A_.set_ylabel(lab); A_.spines[['top', 'right']].set_visible(False); A_.grid(axis='y', color='0.88', lw=0.6); A_.set_axisbelow(True)
    ax[0].set_ylim(-1, 20); ax[0].set_yticks([0, 5, 10, 15, 20]); ax[1].set_ylim(-1.5, 27); ax[1].set_yticks([0, 5, 10, 15, 20, 25]); ax[0].legend(frameon=False, loc='lower left', fontsize=8.5)
    ax[1].set_xticks(list(range(1, 22, 2)) + [22]); ax[1].set_xticklabels([str(q) for q in range(1, 22, 2)] + ['$U$']); ax[1].set_xlabel('$i$'); fig.savefig('profile.pdf', bbox_inches='tight', pad_inches=0.02)
    print('done')


if __name__ == '__main__':
    main()
