"""The animation of the explicit sequence of the paper, part 2: the pictures.

    python3 render_explicit.py WORKDIR [PART ...]      # WORKDIR/part_NN.pkl -> WORKDIR/{en,ja}_NN.mp4, resumable
    python3 render_explicit.py WORKDIR --join          # joins the parts to WORKDIR/fig8_cable_unknotting_{en,ja}.mp4
    python3 render_explicit.py WORKDIR --still PART FRAME OUT.png [en|ja]

Every frame is drawn once; the two languages differ only in the caption, the legend and the encoding.
"""
import math, sys, os, glob, pickle, subprocess, warnings
warnings.filterwarnings('ignore')
import fastgeom
import numpy as np
import cairocffi as cairo
import render2 as R

LANG = ('en', 'ja')
LEGEND = [('red', 'the arc that moves', '動かす弧'), ('shadow', 'shadow: arc lifted above', '影つき：上に浮かせた弧'),
          ('pale', 'pale red: arc pushed below', '淡い赤：下に沈めた弧'), ('tint', 'tint: between old and new place', '色の付いた領域：移動の前と後の間'),
          ('ring', 'dotted circle: disk of a 4-move', '点線の円：4-move を行う円板'), ('cross', 'crossing: under strand fades', '交点：下を通る線は薄くなる'),
          ('glow', 'yellow band: next operation', '黄色の帯：これから操作する箇所')]
X0 = R.W - 462; Y1 = R.H - R.CAP
BAND = (0.80, 0.87, 0.95)
GAP = float(__import__('os').environ.get('FM_GAP', 8.5))        # pixels on each side of the upper strand (render2 uses 6)


def arr(a):
    a.flush()                                                    # a copy: the buffer is freed together with the surface
    return np.frombuffer(a.get_data(), np.uint8).reshape(R.H, R.W, 4).copy()


def mask(b, n):
    return None if b is None else np.unpackbits(b, count=n).astype(bool)


# the two strands of a 4-move have two colours: the mask hl may have the values 0, 1 (red) and 2 (blue)
import inspect
COL = {1: R.RED, 2: (0.10, 0.36, 0.80)}
WIDE = [1.2]                                                  # how much wider the coloured strands are
_ns = dict(vars(R)); _ns['COL'] = COL; _ns['WIDE'] = WIDE
DIM = [R.INK]; _ns['DIM'] = DIM                                  # the colour of the strands that are not coloured (paler during a crossing change)
DISK = {1: ((1.0, 0.74, 0.70), R.RED), 2: ((0.68, 0.82, 1.0), (0.10, 0.36, 0.80))}
_s = inspect.getsource(R.draw_state); _a = 'col = PALE if mz[r] < -1.0 else RED'; assert _s.count(_a) == 1
exec(_s.replace(_a, 'col = PALE if mz[r] < -1.0 else COL[int(hl[idx[0]])]').replace('w = lw + 1.2', 'w = lw + WIDE[0]').replace('col = INK; w = lw', 'col = DIM[0]; w = lw'), _ns)
_s = inspect.getsource(R.fade_unders); _a, _b = 'hlo = hl[io_].mean() > 0.5', '(PALE if np.mean(z[io_]) < -1.0 else RED)'; assert _s.count(_a) == _s.count(_b) == 1
exec(_s.replace(_a, 'hlo = (hl[io_] > 0).mean() > 0.5').replace(_b, '(PALE if np.mean(z[io_]) < -1.0 else COL[max(1, int(np.median(hl[io_])))])').replace('(1.2 if hlo else 0)', '(WIDE[0] if hlo else 0)').replace('if hlo else INK', 'if hlo else DIM[0]'), _ns)


def smooth_curve(P, z, masks, s, step=7.0):
    """more points for drawing: the quadratic B-spline with the points of the curve as control points (it touches every
    segment at its midpoint and stays in the triangles at the corners), with about `step` pixels between two points
    (s: pixels per unit).  Next to a cut the polygon is kept.  The masks belong to the segments.  The diagram does not
    change (checked for a sample of the frames, see the README)."""
    n = len(P); k = int(min(6, math.ceil(float(np.percentile(np.linalg.norm(np.roll(P, -1, 0) - P, axis=1), 90)) * s / step)))
    if k <= 1:
        return P, z, masks
    t = np.arange(k) / k; a = ((1 - t) ** 2 / 2)[None, :, None]; b = ((-2 * t * t + 2 * t + 1) / 2)[None, :, None]; c = (t * t / 2)[None, :, None]
    C = a * np.roll(P, 1, 0)[:, None] + b * P[:, None] + c * np.roll(P, -1, 0)[:, None]     # from one midpoint to the next
    zp, zn = (np.roll(z, 1) + z)[:, None] / 2, (z + np.roll(z, -1))[:, None] / 2; first = (t < 0.5)[None, :]
    Z = np.where(first, zp + (z[:, None] - zp) * (2 * t)[None, :], z[:, None] + (zn - z[:, None]) * (2 * t - 1)[None, :])
    M = [None if m is None else np.where(first, np.roll(m, 1)[:, None], m[:, None]) for m in masks]
    cut = masks[1]
    if cut is None or not cut.any():
        return C.reshape(n * k, 2), Z.reshape(n * k), [None if m is None else m.reshape(n * k) for m in M]
    st = cut | np.roll(cut, 1) | np.roll(cut, -1) | np.roll(cut, 2)       # the ends of a cut segment and their neighbours
    mid = (np.roll(P, 1, 0) + P) / 2; pts, zs, ms = [], [], [[] for _ in masks]
    for i in range(n):
        if st[i]:
            pts += [mid[i], P[i]]; zs += [zp[i, 0], z[i]]
            for q, m in zip(ms, masks):
                if m is not None:
                    q += [m[i - 1], m[i]]
        else:
            pts += list(C[i]); zs += list(Z[i])
            for q, m in zip(ms, M):
                if m is not None:
                    q += list(m[i])
    return np.array(pts), np.array(zs), [None if m is None else np.array(q, m.dtype) for q, m in zip(ms, masks)]


def draw_body(r, b):
    cam = R.Camera(); cam.c, cam.s = b['c'], b['s']
    P, z = b['P'].astype(float), b['z'].astype(float); n = len(P)
    hl, cut, glow = (mask(b[k], n) for k in ('hl', 'cut', 'glow'))
    if b.get('hl2') is not None:
        WIDE[0] = 3.0; hl = hl.astype(int) + mask(b['hl2'], n)                  # 2 on the second strand
    P, z, (hl, cut, glow) = smooth_curve(P, z, [hl, cut, glow], cam.s)
    d_ = 0.78 * float(b.get('dim', 0.0)); DIM[0] = tuple((1 - d_) * x + d_ * y for x, y in zip(R.INK, R.BG))
    if b.get('hl2') is None:
        WIDE[0] = 1.2
    surf, ctx = R.new_frame()
    ctx.rectangle(0, 0, X0, Y1); ctx.clip()
    if b.get('band') is not None and b['band'][1] > 0.01:        # the faces between the two strands of a double
        ctx.push_group(); ctx.set_source_rgb(*BAND)
        for Q in b['band'][0]:
            T = cam.T(Q.astype(float)); ctx.move_to(*T[0])
            for q in T[1:]:
                ctx.line_to(*q)
            ctx.close_path(); ctx.fill()
        ctx.pop_group_to_source(); ctx.paint_with_alpha(b['band'][1])
    if b.get('face') is not None and b['face'][1] > 0.01:        # the face between the two crossings of a 4-move
        T = cam.T(b['face'][0].astype(float)); ctx.move_to(*T[0])
        for q_ in T[1:]:
            ctx.line_to(*q_)
        ctx.close_path(); ctx.set_source_rgba(0.90, 0.90, 0.88, b['face'][1]); ctx.fill()
    disks = []
    for c, rad, al, up in b.get('marks', ()):                    # the crossings that change: a disk under the strands in the colour of the strand on top
        fill, line = DISK[3 - up if b.get('after') else up]
        q = cam.T(np.array([c]))[0]; pu = float(b.get('pulse', 0.0)); rr = min(max(rad * cam.s, 38.0), 62.0) * (1 + 0.25 * pu); disks.append((q[0], q[1], rr, al, pu, line))
        ctx.new_path(); ctx.set_source_rgba(*fill, al); ctx.arc(q[0], q[1], rr, 0, 2 * np.pi); ctx.fill()
    if b.get('core') is not None and b['core'][2] > 0.01:        # the companion, inside the band
        Q, zq, al = b['core']; ctx.push_group()
        R.draw_state(ctx, cam, Q.astype(float), zq.astype(float), lw=3.0, halo_extra=0.0, shadow=False)
        ctx.pop_group_to_source(); ctx.paint_with_alpha(0.45 * al)
    _ns['draw_state'](ctx, cam, P, z, hl=hl, cut=cut, halo_extra=float(b.get('halo', 12.0)))   # thin doubles: a narrow halo
    _ns['fade_unders'](ctx, cam, P, z, hl=hl, cut=cut, gap=GAP * min(1.0, float(b.get('halo', 12.0)) / 12.0))   # the white gap of the under strand at a crossing
    R.glow_path(ctx, cam, P, glow, r['glow_a'])
    if r['tint'] is not None:
        R.tint_polygon(ctx, cam, r['tint'].astype(float), r['tint_a'])
    for c, rad, a in r['rings']:
        R.ring(ctx, cam, c, rad, alpha=a)
    for x, y, rr, al, pu, line in disks:
        ctx.new_path(); ctx.set_source_rgba(*line, al); ctx.set_line_width(4.0 + 2.0 * pu); ctx.arc(x, y, rr, 0, 2 * np.pi); ctx.stroke()
    if b.get('mark') is not None:                                # a place to look at (not the disk of a 4-move)
        c, rad, a = b['mark']; q = cam.T(np.array([c]))[0]; ctx.new_path(); ctx.set_source_rgba(*R.BLUE, a)
        ctx.set_line_width(2.5); ctx.arc(q[0], q[1], rad * cam.s, 0, 2 * np.pi); ctx.stroke()
    ctx.reset_clip()
    if r['inset'] > 0.02:
        R.inset(ctx, P, z, cam.view_box(), r['inset'], hl=hl)
    return surf


def picture(r):
    a = arr(draw_body(r, r))
    if 'z2' in r:                                                # the over and under strands change
        import cv2
        b2 = dict(r); b2['z'] = r['z2']; b2['after'] = True; a = cv2.addWeighted(a, 1 - r['mix'], arr(draw_body(r, b2)), r['mix'], 0)
    if 'blend' in r:
        import cv2
        b2, t = r['blend']; a = cv2.addWeighted(a, 1 - t, arr(draw_body(r, b2)), t, 0)
    return a


_side, _cap = {}, {}


def side(l):
    """the static layer to the right of the picture: line and legend, as (rows, columns, pixels) below the inset"""
    if l not in _side:
        rows = [(k, (e, j)[l]) for k, e, j in LEGEND]
        surf, ctx = R.new_frame()
        ctx.set_source_rgb(0.85, 0.86, 0.84); ctx.rectangle(X0, 40, 1.5, R.H - R.CAP - 70); ctx.fill()
        legend(ctx, rows); _side[l] = arr(surf).copy()
    return _side[l]


def legend(ctx, rows):
    """R.legend with the given texts: its list of rows is a constant of the function, so the texts are replaced while it runs"""
    ja = {'動かす弧': 0, '影つき：図式全体の上に浮かせた弧': 1, '淡い赤：図式全体の下に沈めた弧': 2, '色の付いた領域：弧が通過する範囲': 3,
          '点線の円：4-move を行う円板': 4, '交点：下を通る線は手前で薄くなる': 5, '黄色の帯：これから操作する箇所': 6}

    class Ctx:
        def __getattr__(self, k):
            return getattr(ctx, k)

        def show_text(self, t):
            ctx.show_text(rows[ja[t]][1])
    R.legend(Ctx())


def cap(meta, l):
    key = (l, repr(meta))
    if key not in _cap:
        title, sub, right, badge = meta
        surf, ctx = R.new_frame()
        R.caption(ctx, title[l], sub[l], right[l], None if badge is None else (badge[0][l], badge[1]))
        if len(_cap) > 40:
            _cap.clear()
        _cap[key] = arr(surf)[Y1:].copy()
    return _cap[key]


def compose(body, r, l):
    out = body.copy(); s = side(l)
    if r['inset'] > 0.02:
        out[:, X0:X0 + 4] = s[:, X0:X0 + 4]; out[372:Y1, X0:] = s[372:Y1, X0:]
    else:
        out[:Y1, X0:] = s[:Y1, X0:]
    out[Y1:] = cap(r['meta'], l)
    return out


def encoder(path):
    return subprocess.Popen(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'rawvideo', '-pix_fmt', 'bgr0', '-s', f'{R.W}x{R.H}', '-r', '30', '-i', '-',
                             '-vf', 'scale=out_color_matrix=bt709:out_range=tv,format=yuv420p', '-c:v', 'libx264', '-preset', 'medium', '-tune', 'animation',
                             '-crf', '23', '-threads', '1', '-colorspace', 'bt709', '-color_primaries', 'bt709', '-color_trc', 'bt709', '-f', 'mp4', path],
                            stdin=subprocess.PIPE)


def load(work, k):
    return pickle.load(open(f'{work}/part_{k:02d}.pkl', 'rb'))


def render(work, k):
    outs = [f'{work}/{l}_{k:02d}.mp4' for l in LANG]
    if all(map(os.path.exists, outs)):
        return
    rec = load(work, k)
    enc = [encoder(o + '.tmp') for o in outs]
    last = body = None
    for r in rec:
        body = picture(r)
        for l, e in enumerate(enc):
            e.stdin.write(compose(body, r, l).tobytes())
    for e, o in zip(enc, outs):
        e.stdin.close(); assert e.wait() == 0
        os.replace(o + '.tmp', o)
    print('part', k, len(rec), 'frames', flush=True)


if __name__ == '__main__':
    work, args = sys.argv[1], sys.argv[2:]
    if args and args[0] == '--still':
        rec = load(work, int(args[1])); r = rec[int(args[2])]
        a = compose(picture(r), r, LANG.index(args[4]) if len(args) > 4 else 0)
        import cv2; cv2.imwrite(args[3], a[:, :, :3])
    elif args and args[0] == '--join':
        for l in LANG:
            fs = sorted(glob.glob(f'{work}/{l}_[0-9][0-9].mp4')); assert len(fs) == 23, len(fs)
            open(f'{work}/{l}.txt', 'w').write(''.join(f"file '{os.path.abspath(f)}'\n" for f in fs))
            subprocess.run(['ffmpeg', '-y', '-loglevel', 'error', '-f', 'concat', '-safe', '0', '-i', f'{work}/{l}.txt', '-c', 'copy',
                            '-movflags', '+faststart', f'{work}/fig8_cable_unknotting_{l}.mp4'], check=True)
    else:
        for k in map(int, args) if args else range(23):
            render(work, k)
