"""Render knot states with cairo (painter's algorithm on heights)."""
import math
import numpy as np
import cairocffi as cairo

W, H = 1280, 720
BG = (0.965, 0.968, 0.958)
INK = (0.10, 0.12, 0.14)
RED = (0.80, 0.18, 0.16)
MUTED = (0.38, 0.42, 0.45)
FONT = "Noto Sans CJK JP"


class Camera:
    def __init__(self):
        self.c = None; self.s = None

    def update(self, P, smooth=0.15, area=(40, 40, W - 40, H - 110), focus=None, fw=0.0):
        lo, hi = P.min(0), P.max(0)
        if focus is not None and fw > 0:
            flo, fhi = focus
            lo = lo + fw * (flo - lo); hi = hi + fw * (fhi - hi)
        c = (lo + hi) / 2
        x0, y0, x1, y1 = area
        s = min((x1 - x0) / max(hi[0] - lo[0], 1e-6), (y1 - y0) / max(hi[1] - lo[1], 1e-6))
        if self.c is None:
            self.c, self.s = c, s
        else:
            self.c = self.c + smooth * (c - self.c)
            self.s = self.s + smooth * (s - self.s)
        self.area = area

    def T(self, P):
        x0, y0, x1, y1 = self.area
        cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
        Q = (P - self.c) * self.s
        return np.stack([cx + Q[:, 0], cy - Q[:, 1]], 1)


def draw_state(ctx, cam, P, z, hl=None, cut=None, lw=3.0, extras=()):
    """painter's algorithm on runs of segments grouped by height sign."""
    Q = cam.T(P)
    N = len(Q)
    zz = (z + np.roll(z, -1)) / 2
    if hl is None:
        hl = np.zeros(N, bool)
    if cut is None:
        cut = np.zeros(N, bool)
    # split into runs: break where the height sign changes, the highlight changes, or every 6 segments
    runs = []
    cur = [0]
    for i in range(1, N):
        brk = (np.sign(round(zz[i], 2)) != np.sign(round(zz[i - 1], 2))) or (hl[i] != hl[i - 1]) or cut[i] or cut[i - 1] or len(cur) >= 6
        if brk:
            runs.append(cur); cur = []
        cur.append(i)
    runs.append(cur)
    order = sorted(range(len(runs)), key=lambda r: float(np.mean(zz[runs[r]])))
    halo = lw + 6.0
    ctx.set_line_join(cairo.LINE_JOIN_ROUND)
    for r in order:
        idx = runs[r]
        if cut[idx[0]]:
            a, b = Q[idx[0]], Q[(idx[0] + 1) % N]
            ctx.set_source_rgb(*RED); ctx.set_line_width(1.6); ctx.set_dash([4, 4])
            ctx.move_to(*a); ctx.line_to(*b); ctx.stroke(); ctx.set_dash([])
            continue
        pts = [Q[i] for i in idx] + [Q[(idx[-1] + 1) % N]]
        ctx.set_line_cap(cairo.LINE_CAP_BUTT)
        ctx.set_source_rgb(*BG); ctx.set_line_width(halo)
        ctx.move_to(*pts[0])
        for q in pts[1:]:
            ctx.line_to(*q)
        ctx.stroke()
        col = RED if hl[idx[0]] else INK
        ctx.set_source_rgb(*col)
        ctx.set_line_cap(cairo.LINE_CAP_ROUND)
        ctx.set_line_width(lw + (1.0 if hl[idx[0]] else 0))
        ctx.move_to(*pts[0])
        for q in pts[1:]:
            ctx.line_to(*q)
        ctx.stroke()
    for e in extras:
        e(ctx, cam)


def caption(ctx, title, sub, right=''):
    ctx.set_source_rgb(*BG)
    ctx.rectangle(0, H - 92, W, 92); ctx.fill()
    ctx.set_source_rgb(0.85, 0.86, 0.84)
    ctx.rectangle(40, H - 92, W - 80, 1); ctx.fill()
    ctx.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_BOLD)
    ctx.set_font_size(26); ctx.set_source_rgb(*INK)
    ctx.move_to(40, H - 52); ctx.show_text(title)
    ctx.select_font_face(FONT, cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
    ctx.set_font_size(19); ctx.set_source_rgb(*MUTED)
    ctx.move_to(40, H - 22); ctx.show_text(sub)
    if right:
        ctx.set_font_size(20)
        ext = ctx.text_extents(right)
        ctx.move_to(W - 40 - ext[4], H - 52); ctx.set_source_rgb(*INK); ctx.show_text(right)


def new_frame():
    surf = cairo.ImageSurface(cairo.FORMAT_RGB24, W, H)
    ctx = cairo.Context(surf)
    ctx.set_source_rgb(*BG); ctx.paint()
    return surf, ctx


def frame_bytes(surf):
    buf = surf.get_data()
    a = np.frombuffer(buf, np.uint8).reshape(H, surf.get_stride() // 4, 4)[:, :W, :3]
    return a[:, :, ::-1].copy()   # BGRA -> RGB
