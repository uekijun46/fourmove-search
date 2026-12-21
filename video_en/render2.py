"""Rendering (v2): 1920x1080, shadows for lifted arcs, region tint, inset overview."""
import math
import numpy as np
import cairocffi as cairo

W, H = 1920, 1080
CAP = 138
BG = (0.965, 0.968, 0.958)
INK = (0.10, 0.12, 0.14)
RED = (0.80, 0.18, 0.16)
PALE = (0.90, 0.62, 0.60)
MUTED = (0.38, 0.42, 0.45)
BLUE = (0.16, 0.36, 0.66)
FONT = "Noto Sans CJK JP"
AREA = (60, 40, W - 480, H - CAP - 24)


class Camera:
    def __init__(self, area=AREA):
        self.c = None; self.s = None; self.area = area

    def target(self, lo, hi):
        x0, y0, x1, y1 = self.area
        c = (lo + hi) / 2
        s = min((x1 - x0) / max(hi[0] - lo[0], 1e-6), (y1 - y0) / max(hi[1] - lo[1], 1e-6))
        return c, s

    def update(self, P, smooth=0.25, focus=None, fw=0.0):
        lo, hi = P.min(0), P.max(0)
        c, s = self.target(lo, hi)
        if focus is not None and fw > 0:
            cf, sf = self.target(*focus)
            sf = max(sf, s)
            # interpolate the scale geometrically, the centre in screen terms
            s = s * (sf / s) ** fw
            c = c + (cf - c) * fw
        if self.c is None:
            self.c, self.s = c, s
        else:
            self.c = self.c + smooth * (c - self.c)
            self.s = self.s * (s / self.s) ** smooth

    def rescale(self, mean, k):
        """the geometry was replaced by (P - mean) * k; keep the picture still."""
        if self.c is not None:
            self.c = (self.c - mean) * k
            self.s = self.s / k

    def T(self, P):
        x0, y0, x1, y1 = self.area
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        Q = (np.asarray(P) - self.c) * self.s
        return np.stack([cx + Q[:, 0], cy - Q[:, 1]], 1)

    def view_box(self):
        x0, y0, x1, y1 = self.area
        hw = (x1 - x0) / 2 / self.s; hh = (y1 - y0) / 2 / self.s
        return self.c - np.array([hw, hh]), self.c + np.array([hw, hh])


def _path(ctx, pts):
    ctx.move_to(*pts[0])
    for q in pts[1:]:
        ctx.line_to(*q)


def draw_state(ctx, cam, P, z, hl=None, cut=None, lw=4.2, halo_extra=7.0, shadow=True, Q=None, tube=False, core_frac=0.42):
    Q = cam.T(P) if Q is None else Q
    N = len(Q)
    zz = (z + np.roll(z, -1)) / 2
    if hl is None:
        hl = np.zeros(N, bool)
    if cut is None:
        cut = np.zeros(N, bool)
    runs = []
    cur = [0]
    for i in range(1, N):
        brk = (np.sign(round(zz[i], 2)) != np.sign(round(zz[i - 1], 2))) or (hl[i] != hl[i - 1]) or cut[i] or cut[i - 1] or len(cur) >= 6
        if brk:
            runs.append(cur); cur = []
        cur.append(i)
    runs.append(cur)
    mz = [float(np.mean(zz[r])) for r in runs]
    order = sorted(range(len(runs)), key=lambda r: mz[r])
    halo = lw + halo_extra
    ctx.set_line_join(cairo.LINE_JOIN_ROUND)
    shadow_done = False
    for r in order:
        idx = runs[r]
        if cut[idx[0]]:
            a, b = Q[idx[0]], Q[(idx[0] + 1) % N]
            ctx.set_source_rgb(*RED); ctx.set_line_width(2.2); ctx.set_dash([6, 6])
            ctx.move_to(*a); ctx.line_to(*b); ctx.stroke(); ctx.set_dash([])
            continue
        if shadow and not shadow_done and mz[r] > 1.15:
            shadow_done = True
            # one stroke for the whole shadow of the lifted part, offset by height
            ctx.set_line_cap(cairo.LINE_CAP_ROUND)
            ctx.push_group()
            ctx.set_source_rgba(0, 0, 0, 1)
            ctx.set_line_width(lw + 4)
            for i in range(N):
                if zz[i] > 1.15:
                    o = 4.5 * min(zz[i], 3.2)
                    a, b = Q[i] + o, Q[(i + 1) % N] + o
                    ctx.move_to(*a); ctx.line_to(*b)
            ctx.stroke()
            ctx.pop_group_to_source()
            ctx.paint_with_alpha(0.16)
        pts = [Q[i] for i in idx] + [Q[(idx[-1] + 1) % N]]
        ctx.set_line_cap(cairo.LINE_CAP_BUTT)
        ctx.set_source_rgb(*BG); ctx.set_line_width(halo)
        _path(ctx, pts); ctx.stroke()
        if hl[idx[0]]:
            col = PALE if mz[r] < -1.0 else RED
            w = lw + 1.2
        else:
            col = INK; w = lw
        ctx.set_source_rgb(*col)
        if not tube:
            ctx.set_line_cap(cairo.LINE_CAP_ROUND)
            ctx.set_line_width(w)
            _path(ctx, pts); ctx.stroke()
        else:
            ctx.set_line_cap(cairo.LINE_CAP_BUTT)
            ctx.set_line_width(w)
            _path(ctx, pts); ctx.stroke()
            ext = [Q[(idx[0] - 1) % N]] + pts + [Q[(idx[-1] + 2) % N]]
            core = (1.0, 1.0, 1.0) if col is INK else ((1.0, 0.80, 0.78) if col is RED else (1.0, 0.92, 0.91))
            ctx.set_source_rgb(*core)
            ctx.set_line_cap(cairo.LINE_CAP_ROUND)
            ctx.set_line_width(w * core_frac)
            _path(ctx, ext); ctx.stroke()


def tint_polygon(ctx, cam, poly, alpha=1.0, col=(1.0, 0.86, 0.84)):
    """multiply a light colour over a region (black lines stay black)."""
    if poly is None or len(poly) < 3 or alpha <= 0.01:
        return
    Q = cam.T(poly)
    ctx.save()
    ctx.set_operator(cairo.OPERATOR_MULTIPLY)
    ctx.set_fill_rule(cairo.FILL_RULE_EVEN_ODD)
    _path(ctx, Q); ctx.close_path()
    ctx.set_source_rgba(col[0], col[1], col[2], alpha)
    ctx.fill()
    ctx.restore()


GLOW = (1.0, 0.80, 0.30)


def glow_path(ctx, cam, P, mask, alpha, lw=4.2):
    """amber band (multiplied, so black lines stay black) along the masked part of the curve."""
    if mask is None or alpha <= 0.01 or not np.any(mask):
        return
    Q = cam.T(P)
    N = len(Q)
    ctx.save()
    ctx.set_operator(cairo.OPERATOR_MULTIPLY)
    ctx.set_line_cap(cairo.LINE_CAP_ROUND); ctx.set_line_join(cairo.LINE_JOIN_ROUND)
    ctx.set_source_rgba(GLOW[0], GLOW[1], GLOW[2], min(1.0, alpha))
    ctx.set_line_width(lw + 22)
    i = 0
    while i < N:
        if mask[i]:
            j = i
            while j + 1 < N and mask[j + 1]:
                j += 1
            pts = Q[i:j + 2] if j + 1 < N else Q[i:j + 1]
            if len(pts) >= 2:
                _path(ctx, pts)
            i = j + 1
        else:
            i += 1
    ctx.stroke()
    ctx.restore()


def ring(ctx, cam, c, rad, col=RED, alpha=1.0):
    q = cam.T(np.array([c]))[0]
    ctx.new_path()
    ctx.set_source_rgba(col[0], col[1], col[2], alpha); ctx.set_line_width(2.0); ctx.set_dash([8, 6])
    ctx.arc(q[0], q[1], rad * cam.s, 0, 2 * math.pi); ctx.stroke(); ctx.set_dash([])


def inset(ctx, P, z, view, alpha, hl=None, box=(W - 440, 60, 400, 300)):
    """small overview of the whole diagram with the current view marked."""
    if alpha <= 0.02:
        return
    x, y, w, h = box
    ctx.push_group()
    ctx.set_source_rgb(1, 1, 1); ctx.rectangle(x, y, w, h); ctx.fill_preserve()
    ctx.set_source_rgb(0.75, 0.76, 0.74); ctx.set_line_width(1.5); ctx.stroke()
    cam = Camera(area=(x + 14, y + 14, x + w - 14, y + h - 14))
    cam.update(P, smooth=1.0)
    draw_state(ctx, cam, P, z, hl=hl, lw=1.6, halo_extra=3.0, shadow=False)
    lo, hi = view
    a = cam.T(np.array([[lo[0], hi[1]], [hi[0], lo[1]]]))
    ctx.rectangle(x, y, w, h); ctx.clip()
    ctx.set_source_rgb(*BLUE); ctx.set_line_width(2.0)
    ctx.rectangle(a[0][0], a[0][1], a[1][0] - a[0][0], a[1][1] - a[0][1]); ctx.stroke()
    ctx.reset_clip()
    ctx.pop_group_to_source()
    ctx.paint_with_alpha(alpha)


def caption(ctx, title, sub, right='', badge=None):
    ctx.set_source_rgb(*BG)
    ctx.rectangle(0, H - CAP, W, CAP); ctx.fill()
    ctx.set_source_rgb(0.85, 0.86, 0.84)
    ctx.rectangle(60, H - CAP, W - 120, 1.5); ctx.fill()
    x = 60
    if badge:
        txt, col = badge
        ctx.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_BOLD)
        ctx.set_font_size(24)
        ext = ctx.text_extents(txt)
        bw = ext[4] + 28
        ctx.set_source_rgb(*col)
        rr = 8; bx, by, bh = x, H - CAP + 30, 44
        ctx.new_sub_path()
        ctx.arc(bx + bw - rr, by + rr, rr, -math.pi / 2, 0); ctx.arc(bx + bw - rr, by + bh - rr, rr, 0, math.pi / 2)
        ctx.arc(bx + rr, by + bh - rr, rr, math.pi / 2, math.pi); ctx.arc(bx + rr, by + rr, rr, math.pi, 3 * math.pi / 2)
        ctx.close_path(); ctx.fill()
        ctx.set_source_rgb(1, 1, 1); ctx.move_to(bx + 14, by + 31); ctx.show_text(txt)
        x = bx + bw + 18
    ctx.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_BOLD)
    ctx.set_font_size(36); ctx.set_source_rgb(*INK)
    ctx.move_to(x, H - CAP + 64); ctx.show_text(title)
    ctx.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
    ctx.set_font_size(27); ctx.set_source_rgb(*MUTED)
    ctx.move_to(60, H - CAP + 110); ctx.show_text(sub)
    if right:
        ctx.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
        ctx.set_font_size(28)
        ext = ctx.text_extents(right)
        ctx.move_to(W - 60 - ext[4], H - CAP + 64); ctx.set_source_rgb(*INK); ctx.show_text(right)


def new_frame():
    surf = cairo.ImageSurface(cairo.FORMAT_RGB24, W, H)
    ctx = cairo.Context(surf)
    ctx.set_source_rgb(*BG); ctx.paint()
    return surf, ctx


def frame_bytes(surf):
    surf.flush()
    buf = surf.get_data()
    a = np.frombuffer(buf, np.uint8).reshape(H, surf.get_stride() // 4, 4)[:, :W, :3]
    return a[:, :, ::-1].copy()


def legend(ctx, x=W - 440, y=410):
    ctx.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
    ctx.set_font_size(22)
    rows = [('red', 'the arc that moves'), ('shadow', 'shadow: arc lifted above'),
            ('pale', 'pale red: arc pushed below'), ('tint', 'tint: area swept by the arc'),
            ('ring', 'dotted circle: disk of a 4-move'), ('cross', 'crossing: under strand fades'),
            ('glow', 'yellow band: next operation')]
    for k, (kind, txt) in enumerate(rows):
        yy = y + k * 46
        x0, x1 = x + 4, x + 58
        if kind == 'glow':
            ctx.set_source_rgb(*GLOW); ctx.set_line_width(22); ctx.set_line_cap(cairo.LINE_CAP_ROUND)
            ctx.move_to(x0 + 6, yy); ctx.line_to(x1 - 6, yy); ctx.stroke()
            ctx.set_source_rgb(*RED); ctx.set_line_width(5.4)
            ctx.move_to(x0, yy); ctx.line_to(x1, yy); ctx.stroke()
        elif kind == 'cross':
            cx = (x0 + x1) / 2
            g = cairo.LinearGradient(cx, yy - 18, cx, yy + 18)
            g.add_color_stop_rgb(0.0, *INK); g.add_color_stop_rgb(0.32, 0.62, 0.63, 0.63)
            g.add_color_stop_rgb(0.68, 0.62, 0.63, 0.63); g.add_color_stop_rgb(1.0, *INK)
            ctx.set_source(g); ctx.set_line_width(4.2); ctx.set_line_cap(cairo.LINE_CAP_BUTT)
            ctx.move_to(cx, yy - 18); ctx.line_to(cx, yy - 8.5); ctx.move_to(cx, yy + 8.5); ctx.line_to(cx, yy + 18); ctx.stroke()
            ctx.set_source_rgb(*INK); ctx.move_to(x0, yy); ctx.line_to(x1, yy); ctx.stroke()
        elif kind == 'tint':
            ctx.set_source_rgb(1.0, 0.86, 0.84); ctx.rectangle(x0, yy - 14, x1 - x0, 28); ctx.fill()
        elif kind == 'ring':
            ctx.new_path()
            ctx.set_source_rgb(*RED); ctx.set_line_width(2.0); ctx.set_dash([8, 6])
            ctx.arc((x0 + x1) / 2, yy, 13, 0, 2 * math.pi); ctx.stroke(); ctx.set_dash([])
        else:
            if kind == 'shadow':
                ctx.set_source_rgba(0, 0, 0, 0.16); ctx.set_line_width(8.2)
                ctx.move_to(x0 + 6, yy + 6); ctx.line_to(x1 + 6, yy + 6); ctx.stroke()
            ctx.set_source_rgb(*(PALE if kind == 'pale' else RED)); ctx.set_line_width(5.4)
            ctx.set_line_cap(cairo.LINE_CAP_ROUND)
            ctx.move_to(x0, yy); ctx.line_to(x1, yy); ctx.stroke()
        ctx.set_source_rgb(*MUTED); ctx.move_to(x + 76, yy + 8); ctx.show_text(txt)


def fade_unders(ctx, cam, P, z, hl=None, cut=None, lw=4.2, gap=6.0, r_px=24.0, amount=0.55):
    """lighten the under strand as it approaches each crossing (it 'sinks' into the gap).
    Over/under is read off the heights, as for the diagram itself."""
    from geom import extract, cumlen
    ex = extract(P, z)
    if ex['n'] == 0:
        return
    N = len(P)
    if hl is None:
        hl = np.zeros(N, bool)
    Q = cam.T(P)
    S, L = cumlen(P)
    tot = S[-1]
    zz = (z + np.roll(z, -1)) / 2
    lifted = Q[np.abs(zz) > 1.15]
    r_w = r_px / cam.s * 1.2
    D = np.roll(P, -1, axis=0) - P
    byc = {}
    for s_, c, kind, i, t in ex['passes']:
        byc.setdefault(c, {})[kind] = (s_, i, t)
    def piece(s0):
        d = (S[:-1] - s0 + tot / 2) % tot - tot / 2
        idx = np.nonzero(np.abs(d) < r_w)[0]
        return idx[np.argsort(d[idx])]
    for c, d_ in byc.items():
        if 'over' not in d_ or 'under' not in d_:
            continue
        so, io, to = d_['over']; su, iu, tu = d_['under']
        X = cam.T((P[io] + to * D[io])[None])[0]
        if not (-40 < X[0] < W + 40 and -40 < X[1] < H + 40):
            continue
        if len(lifted) and np.min(np.linalg.norm(lifted - X, axis=1)) < r_px and abs(zz[io]) < 1.15:
            continue          # a lifted arc passes here: leave the picture as painted
        iu_ = piece(su); io_ = piece(so)
        if len(iu_) < 2 or len(io_) < 2:
            continue
        if cut is not None and (cut[iu_].any() or cut[io_].any()):
            continue
        g = cairo.RadialGradient(X[0], X[1], 0, X[0], X[1], r_px)
        g.add_color_stop_rgba(0.0, BG[0], BG[1], BG[2], amount)
        g.add_color_stop_rgba(0.45, BG[0], BG[1], BG[2], amount * 0.7)
        g.add_color_stop_rgba(1.0, BG[0], BG[1], BG[2], 0.0)
        ctx.save()
        ctx.set_line_cap(cairo.LINE_CAP_ROUND); ctx.set_line_join(cairo.LINE_JOIN_ROUND)
        ctx.set_source(g); ctx.set_line_width(lw + 3.0)
        _path(ctx, Q[iu_]); ctx.stroke()
        # restore the gap and the over strand right at the crossing
        ctx.arc(X[0], X[1], lw + gap + 3, 0, 2 * math.pi); ctx.clip()
        ctx.set_line_cap(cairo.LINE_CAP_BUTT)
        ctx.set_source_rgb(*BG); ctx.set_line_width(lw + 2 * gap)
        _path(ctx, Q[io_]); ctx.stroke()
        hlo = hl[io_].mean() > 0.5
        col = (PALE if np.mean(z[io_]) < -1.0 else RED) if hlo else INK
        ctx.set_source_rgb(*col); ctx.set_line_width(lw + (1.2 if hlo else 0))
        ctx.set_line_cap(cairo.LINE_CAP_ROUND)
        _path(ctx, Q[io_]); ctx.stroke()
        ctx.restore()
