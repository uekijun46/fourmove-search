"""Continuous animation of the 27-move unknotting (v2).

usage: python anim_build2.py OUT.mp4 [first_step last_step] [--norender]
"""
import sys, math, pickle, time
import numpy as np
import imageio_ffmpeg
from odraw import Drawing
from geom import extract, zprofile, resample, cumlen, code, refine, extract_track
from relax2 import relax2
from move import Raster, resample_open, rest_heights, arc_heights, lifted_heights, chaikin
import move as mv1
from move2 import plan_reroute2, choose_gate, route_through2, relax_route, crossing_points
from fourmove import plan_fourmove, build_curve
from record import isomorphism
from quality import quality, fmt
import render2 as R

FPS = 30
SP = 0.02
TIP_MODE = 'morph'   # 'dissolve' or 'morph'
LSCALE = 1.2      # scale at which tidying runs (compact)
MSCALE = 1.2      # scale at which moves are computed (roomy in units of SP)
steps = pickle.load(open('chain_frames.pkl', 'rb'))
LOGF = None
QLOG = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    if LOGF:
        LOGF.write(s + '\n'); LOGF.flush()


def ease(t):
    t = min(max(t, 0.0), 1.0)
    return t * t * (3 - 2 * t)


def unit(v):
    return v / max(np.linalg.norm(v), 1e-15)


def iso_ex(ex, snap):
    if snap[0] == 0:
        return ex['n'] == 0
    return ex['n'] == snap[0] and isomorphism((ex['n'], ex['adj']), (snap[0], snap[1])) is not None


def iso_ok(P, z, snap):
    return iso_ex(extract(P, z), snap)


def normalise(P, z, n_cross, scale=None):
    total = cumlen(P)[0][-1]
    target = (LSCALE if scale is None else scale) * (90 + 38 * n_cross) * SP
    ex = extract(P, z)
    mean = P.mean(0); k = target / total
    P2 = (P - mean) * k
    if ex['n'] == 0:
        P3, z3 = resample(P2, np.zeros(len(P2)), SP)
        return P3, z3, mean, k
    ex2 = extract_track(P2, ex)
    rr = refine(P2, ex2, SP) if ex2 is not None else None
    if rr is None or code(extract(rr[0], rr[1])) != code(ex):
        return P2, z, mean, k
    return rr[0], rr[1], mean, k


def geom_from(sn):
    n, adj, lab = sn
    D = Drawing(n, adj, lab)
    P = np.array(D.poly, float); P[:, 1] *= -1
    P -= P.mean(0); P /= np.abs(P).max()
    z = np.zeros(len(P))
    for (idx, l, k) in D.passes:
        z[idx] = 1.0 if k == 'over' else -1.0
    P, z = resample(P, z, SP / 2)
    ex = extract(P, z)
    z = zprofile(P, ex['passes'], ex['total'])
    P, z, _, _ = normalise(P, z, n)
    ex = extract(P, z)
    return P, zprofile(P, ex['passes'], ex['total'])


def bbox(*arrs, pad=0.0, minhalf=0.0):
    A = np.vstack(arrs)
    lo, hi = A.min(0), A.max(0)
    c = (lo + hi) / 2
    h = np.maximum((hi - lo) / 2 + pad, minhalf)
    return c - h, c + h


def cap_zoom(mv, P, focus, gmax):
    g = mv.zoom_gain(P, focus)
    if g <= gmax:
        return focus
    c = (focus[0] + focus[1]) / 2; h = (focus[1] - focus[0]) / 2 * (g / gmax)
    return c - h, c + h


# ---------------------------------------------------------------- movie
class Movie:
    def __init__(self, path, render=True):
        self.render = render
        if render:
            self.w = imageio_ffmpeg.write_frames(path, (R.W, R.H), fps=FPS, quality=None, macro_block_size=8,
                                                 output_params=['-crf', '24', '-preset', 'medium', '-pix_fmt', 'yuv420p'])
            self.w.send(None)
        self.cam = R.Camera()
        self.count = 0
        self.title = ''; self.sub = ''; self.right = ''; self.badge = None

    def zoom_gain(self, P, focus):
        s_full = self.cam.target(P.min(0), P.max(0))[1]
        s_f = self.cam.target(*focus)[1]
        return s_f / s_full

    def frame(self, P, z, hl=None, cut=None, focus=None, fw=0.0, tint=None, tint_a=0.0, rings=(), smooth=0.2,
              glow=None, glow_a=0.0, blend=None):
        self.cam.update(P, smooth=smooth, focus=focus, fw=fw)
        self.count += 1
        if not self.render:
            return
        def body(P_, z_, hl_, cut_, glow_):
            surf, ctx = R.new_frame()
            ctx.rectangle(0, 0, R.W - 462, R.H - R.CAP); ctx.clip()
            R.draw_state(ctx, self.cam, P_, z_, hl=hl_, cut=cut_, halo_extra=12.0)
            R.fade_unders(ctx, self.cam, P_, z_, hl=hl_, cut=cut_)
            R.glow_path(ctx, self.cam, P_, glow_, glow_a)
            if tint is not None:
                R.tint_polygon(ctx, self.cam, tint, tint_a)
            for rg in rings:
                R.ring(ctx, self.cam, rg[0], rg[1], alpha=(rg[2] if len(rg) > 2 else 1.0))
            ctx.reset_clip()
            return surf, ctx
        surf, ctx = body(P, z, hl, cut, glow)
        if blend is not None:
            # cross-dissolve to a second state (used for a short planar re-shaping of the finger tips)
            (P2, z2, hl2, cut2, glow2), tb = blend
            s2, c2 = body(P2, z2, hl2, cut2, glow2)
            a1 = R.frame_bytes(surf).astype(np.float32); a2 = R.frame_bytes(s2).astype(np.float32)
            mix = ((1 - tb) * a1 + tb * a2).astype(np.uint8)
            rgba = np.zeros((R.H, surf.get_stride() // 4, 4), np.uint8)
            rgba[:, :R.W, 0] = mix[:, :, 2]; rgba[:, :R.W, 1] = mix[:, :, 1]; rgba[:, :R.W, 2] = mix[:, :, 0]
            surf.flush()
            buf = surf.get_data()
            np.frombuffer(buf, np.uint8)[:] = rgba.reshape(-1)
            surf.mark_dirty()
            ctx = R.cairo.Context(surf)
        ctx.set_source_rgb(0.85, 0.86, 0.84); ctx.rectangle(R.W - 462, 40, 1.5, R.H - R.CAP - 70); ctx.fill()
        s_full = self.cam.target(P.min(0), P.max(0))[1]
        ia = float(np.clip((self.cam.s / s_full - 1.15) / 0.25, 0, 1))
        R.inset(ctx, P, z, self.cam.view_box(), ia, hl=hl)
        R.legend(ctx)
        R.caption(ctx, self.title, self.sub, self.right, self.badge)
        self.w.send(R.frame_bytes(surf).tobytes())

    def hold(self, P, z, k, **kw):
        for _ in range(k):
            self.frame(P, z, **kw)

    def crossfade(self, P1, z1, P2, z2, k=16):
        cam2 = R.Camera(); cam2.update(P2, smooth=1.0)
        for i in range(k):
            t = ease((i + 1) / k)
            self.count += 1
            if not self.render:
                continue
            s1, c1 = R.new_frame(); R.draw_state(c1, self.cam, P1, z1)
            s2, c2 = R.new_frame(); R.draw_state(c2, cam2, P2, z2)
            a = R.frame_bytes(s1).astype(np.float32); b = R.frame_bytes(s2).astype(np.float32)
            img = ((1 - t) * a + t * b).astype(np.uint8)
            surf, ctx = R.new_frame()
            R.caption(ctx, self.title, 'Redrawing the layout (the same diagram, rearranged in the plane)', self.right, self.badge)
            cap = R.frame_bytes(surf)
            img[R.H - R.CAP:] = cap[R.H - R.CAP:]
            self.w.send(img.tobytes())
        self.cam = cam2

    def close(self):
        if self.render:
            self.w.close()


# ---------------------------------------------------------------- tidying
TIDY = ('tidying', R.MUTED)


def show_relax(mv, P, z, steps_=32, frames=12, balloons=(), focus=None, fw0=0.0, title=None, sub=None, rep=3.0, xlong=4.0):
    saved = (mv.title, mv.sub, mv.badge)
    mv.title = title or 'Tidying (an isotopy of the plane)'
    mv.sub = sub or 'The crossings and their over/under information do not change; the diagram only moves to a clearer position.'
    mv.badge = TIDY
    st, (Pf, zf) = relax2(P, z, steps=steps_, sp=SP, balloons=balloons, rep=rep, xlong=xlong)
    seq = [(P, z)] + st
    for k in range(frames):
        j = min(len(seq) - 1, int(round((k + 1) / frames * (len(seq) - 1))))
        mv.frame(seq[j][0], seq[j][1], focus=focus, fw=fw0 * (1 - ease((k + 1) / frames)))
    mv.title, mv.sub, mv.badge = saved
    return Pf, zf


def scale_of(P, n):
    return cumlen(P)[0][-1] / ((90 + 38 * n) * SP)


def play_states(mv, P, z, st, frames, focus=None, fw0=0.0):
    saved = (mv.title, mv.sub, mv.badge)
    mv.title = 'Tidying (an isotopy of the plane)'
    mv.sub = 'The crossings and their over/under information do not change; the diagram only moves to a clearer position.'
    mv.badge = TIDY
    seq = [(P, z)] + st
    for k in range(frames):
        j = min(len(seq) - 1, int(round((k + 1) / frames * (len(seq) - 1))))
        mv.frame(seq[j][0], seq[j][1], focus=focus, fw=fw0 * (1 - ease((k + 1) / frames)))
    mv.title, mv.sub, mv.badge = saved


def tidy(mv, P, z, n, steps_, frames, focus, fwm):
    """tidy at the scale of the move, then shrink step by step toward the compact scale,
    keeping a shrink only if the tidied result stays of good quality."""
    f1 = frames // 2
    P, z = show_relax(mv, P, z, steps_=steps_, frames=f1, focus=focus, fw0=fwm)
    q = quality(P, z, SP)
    for r in range(2):
        if q['score'] >= 0.8:
            break
        c = worst_point(q)
        P, z = show_relax(mv, P, z, steps_=40, frames=8, balloons=[(c, 8 * SP, 2.5)])
        q = quality(P, z, SP)
    cur = scale_of(P, n)
    while cur > LSCALE * 1.05:
        new = max(LSCALE, cur / 1.4)
        P2, z2, mean, k = normalise(P, z, n, new)
        st, (P3, z3) = relax2(P2, z2, steps=max(32, steps_ // 2), sp=SP)
        q3 = quality(P3, z3, SP)
        if q3['score'] < min(0.8, q['score'] - 0.05):
            break
        mv.cam.rescale(mean, k)
        play_states(mv, P2, z2, st, max(6, (frames - f1) // 2))
        P, z, q, cur = P3, z3, q3, new
    return P, z, q


def renorm(mv, P, z, n, scale=None, focus=None):
    P, z, mean, k = normalise(P, z, n, scale)
    mv.cam.rescale(mean, k)
    if focus is not None:
        focus = ((focus[0] - mean) * k, (focus[1] - mean) * k)
    return P, z, focus


# ---------------------------------------------------------------- elementary moves
KIND_JP = {
    'R1': ('R1: remove a kink', 'The red loop has a single crossing; it can be shrunk away.'),
    'R2': ('R2: separate two overlapping arcs', 'The red arc passes over at both crossings; it can be lifted off.'),
    'R3': ('R3: slide an arc across a crossing', 'The red arc is the top (or the bottom) of the three arcs of the triangle; it can slide to the other side of the crossing.'),
    'PU-over': ('lift an over-arc and put it down along another route', 'The red arc passes over at all of its crossings; it can be moved above the whole diagram.'),
    'PU-under': ('pull out an under-arc and thread it along another route', 'The red arc passes under at all of its crossings; it can be moved below the whole diagram.'),
}


def plan_elem(P, z, B, A, kind, hl):
    ex = extract(P, z)
    plan = plan_reroute2(P, z, ex, B, A, kind, hl, SP)
    S, _ = cumlen(P); total = S[-1]
    rest = plan['rest']; old = plan['old_arc']
    ridx = np.array(plan['rest_idx'], int)
    rest_pts = P[ridx]; rest_s = S[ridx]
    Xr = list(crossing_points(P, ex, set(plan['rest_cross'])).values())
    gates = [choose_gate(g, P, S, total, rest_pts, rest_s, Xr, SP) for g in plan['gates']]
    a_pt, b_pt = old[0], old[-1]
    a_dir = unit(old[1] - old[0]); b_dir = unit(old[-1] - old[-2])
    zrest = rest_heights(plan, z); zold = arc_heights(plan, z)
    cands = []
    for div in (3.0, 4.0, 6.0):
        ras = Raster(P, SP, div=div, dil=1)
        route = route_through2(ras, rest, a_pt, a_dir, gates, b_pt, b_dir, Xr, SP)
        if route is None:
            continue
        for smooth in (True, False):
            rt = chaikin(route, 2) if smooth else route
            Rr = relax_route(rt, gates, rest, Xr, SP)
            if Rr is None:
                continue
            zl = lifted_heights(len(Rr), 0, None, plan['typ'])
            newP = np.vstack([Rr[:-1], rest[:-1]])
            newz = np.concatenate([zl[:-1], zrest[:-1]])
            exn = extract(newP, newz)
            if not iso_ex(exn, A):
                continue
            zc = zprofile(newP, exn['passes'], exn['total'])
            q = quality(newP, zc, SP, ex=exn, near=Rr)
            cands.append((q['score'], Rr, newP, newz, zc, q, div))
            break
        if cands and max(c[0] for c in cands) >= 0.9:
            break
    if not cands:
        return None
    best = max(cands, key=lambda c: c[0])
    return dict(plan=plan, old=old, rest=rest, zrest=zrest, zold=zold, route=best[1], newP=best[2],
                newz=best[3], zclean=best[4], q=best[5], div=best[6], gates=gates)


def worst_point(q):
    cand = []
    if q['where_dx'] is not None:
        cand.append((q['dx'] / 2.0, q['where_dx']))
    if q['where_dss'] is not None:
        cand.append((q['dss'] / 1.5, q['where_dss']))
    if q['where_ang'] is not None:
        cand.append((q['ang'] / 35.0, q['where_ang']))
    return min(cand, key=lambda c: c[0])[1] if cand else None


SCALES = (1.0, 1.4, 2.0)


def do_elementary2(mv, P, z, B, A, kind, hl, tag):
    """plan at the compact scale; if the route is poor, rescale the geometry (invisible: the
    camera compensates) so that the raster has more room, and plan again."""
    pl, best = None, None
    base = max(LSCALE, scale_of(P, B[0]))
    for k, f in enumerate(SCALES):
        P, z, _ = renorm(mv, P, z, B[0], base * f)
        try:
            pl = plan_elem(P, z, B, A, kind, hl)
        except Exception as e:
            say('  plan_elem error', tag, repr(e)); pl = None
        if pl is not None:
            pl['P'], pl['z'] = P, z
            if best is None or pl['q']['score'] > best['q']['score'] + 0.05:
                best = pl
            if pl['q']['score'] >= 0.6:
                break
    pl = best
    if pl is None:
        say(f'  {tag}: no route -> spread the diagram')
        P, z = show_relax(mv, P, z, steps_=48, frames=14, rep=3.5, xlong=8.0,
                          title='Making room before the move (an isotopy of the plane)')
        try:
            pl = plan_elem(P, z, B, A, kind, hl)
        except Exception as e:
            pl = None
        if pl is not None:
            pl['P'], pl['z'] = P, z
    if pl is not None and pl['P'] is not P:
        # go back to the scale at which the chosen plan was made
        f = cumlen(pl['P'])[0][-1] / cumlen(P)[0][-1]
        mean = P.mean(0)
        mv.cam.rescale(mean, f)
        P, z = pl['P'], pl['z']
    if pl is None:
        return None
    QLOG.append((tag, 'route', pl['q']['score'], fmt(pl['q'])))
    if pl['q']['score'] < 0.5:
        say(f'  {tag}: accepted low route quality {fmt(pl["q"])}')
    old, route, rest = pl['old'], pl['route'], pl['rest']
    typ = pl['plan']['typ']
    M = max(len(route), len(old))
    o = resample_open(old, M); r = resample_open(route, M)
    zold = pl['zold']
    zo = np.interp(np.linspace(0, 1, M), np.linspace(0, 1, len(zold)), zold)
    zL = lifted_heights(M, 0, None, typ)
    zclean = pl['zclean']; nR = len(route)
    zc_arc = np.interp(np.linspace(0, 1, M), np.linspace(0, 1, nR - 1), zclean[:nR - 1])
    zc_rest = np.concatenate([zclean[nR - 1:], zclean[:1]])
    zrest = pl['zrest']
    hl_mask = np.r_[np.ones(M - 1, bool), np.zeros(len(rest) - 1, bool)]
    poly = np.vstack([old, route[::-1]])

    def state(arc_pts, arc_z, rest_z):
        return np.vstack([arc_pts[:-1], rest[:-1]]), np.concatenate([arc_z[:-1], rest_z[:-1]])
    focus = bbox(old, route, pad=8 * SP, minhalf=18 * SP)
    gain = mv.zoom_gain(P, focus)
    # zoom so that the narrowest gap near the route is at least ~16 px on screen
    q = pl['q']
    feat = max(min(q['dss'], q['dx'], 1.5), 0.4) * SP
    s_full = mv.cam.target(P.min(0), P.max(0))[1]
    need = 16.0 / feat / s_full
    if gain < 1.5 and need <= 1.0:
        focus = None
    else:
        gmax = float(np.clip(max(need, 1.6), 1.6, 3.2))
        focus = cap_zoom(mv, P, focus, gmax)
    fwmax = 1.0 if focus is not None else 0.0
    kw = dict(hl=hl_mask, focus=focus, tint=poly)
    kw['glow'] = hl_mask
    for k in range(26):
        t = ease((k + 1) / 18)
        g = math.sin(math.pi * min(1.0, (k + 1) / 16)) ** 0.6 if k < 16 else 0.0
        g = max(g, 0.55 * ease((k - 8) / 8))
        Pk, zk = state(o, zo, zrest); mv.frame(Pk, zk, fw=fwmax * t, tint_a=ease((k - 10) / 14), glow_a=g, **kw)
    for k in range(10):
        t = ease((k + 1) / 10)
        Pk, zk = state(o, (1 - t) * zo + t * zL, zrest); mv.frame(Pk, zk, fw=fwmax, tint_a=1, glow_a=0.55 - 0.25 * t, **kw)
    for k in range(30):
        t = ease((k + 1) / 30)
        Pk, zk = state((1 - t) * o + t * r, zL, zrest); mv.frame(Pk, zk, fw=fwmax, tint_a=1, glow_a=0.3, **kw)
    for k in range(12):
        t = ease((k + 1) / 12)
        Pk, zk = state(r, (1 - t) * zL + t * zc_arc, (1 - t) * zrest + t * zc_rest)
        mv.frame(Pk, zk, fw=fwmax, tint_a=1 - 0.5 * t, glow_a=0.3 * (1 - t), **kw)
    for k in range(8):
        t = ease((k + 1) / 8)
        mv.frame(Pk, zk, fw=fwmax, tint_a=0.5 * (1 - t), **kw)
    Pn, zn = pl['newP'], zclean
    exn = extract(Pn, zn)
    if exn['n'] == 0:
        Pn, zn = resample(Pn, np.zeros(len(Pn)), SP)
    else:
        for sp_ in (SP, SP / 2):
            rr = refine(Pn, exn, sp_)
            if rr is not None and iso_ok(rr[0], rr[1], A):
                Pn, zn = rr[0], rr[1]; break
    assert iso_ok(Pn, zn, A)
    return Pn, zn, focus, fwmax


def do_elementary_v1(mv, P, z, B, A, kind, hl):
    """fallback: the first version (route through midpoints)."""
    ex = extract(P, z)
    plan = mv1.plan_reroute(P, z, ex, B, A, kind, hl, SP)
    rest = plan['rest']; old = plan['old_arc']
    a_pt, b_pt = old[0], old[-1]
    a_dir = unit(old[1] - old[0]); b_dir = unit(old[-1] - old[-2])
    zrest = rest_heights(plan, z); zold = arc_heights(plan, z)
    found = None
    for div, dil, gr in ((2.0, 1, 3), (3.0, 1, 4), (4.0, 1, 5), (6.0, 1, 6), (8.0, 1, 5), (12.0, 1, 4)):
        ras = Raster(P, SP, div=div, dil=dil)
        route = mv1.route_through(ras, [rest], a_pt, a_dir, plan['gates'], b_pt, b_dir, gate_r=gr)
        if route is None:
            continue
        L = np.sum(np.linalg.norm(np.diff(route, axis=0), axis=1))
        route = resample_open(route, max(8, int(L / SP)))
        zl = lifted_heights(len(route), 0, None, plan['typ'])
        newP = np.vstack([route[:-1], rest[:-1]]); newz = np.concatenate([zl[:-1], zrest[:-1]])
        if iso_ok(newP, newz, A):
            found = (route, newP, newz); break
    if found is None:
        raise RuntimeError('v1: no valid route')
    route, newP, newz = found
    M = max(len(route), len(old))
    o = resample_open(old, M); r = resample_open(route, M)
    zo = np.interp(np.linspace(0, 1, M), np.linspace(0, 1, len(zold)), zold)
    zL = lifted_heights(M, 0, None, plan['typ'])
    exn = extract(newP, newz)
    zclean = zprofile(newP, exn['passes'], exn['total'])
    zc_arc = np.interp(np.linspace(0, 1, M), np.linspace(0, 1, len(route) - 1), zclean[:len(route) - 1])
    zc_rest = np.concatenate([zclean[len(route) - 1:], zclean[:1]])
    hl_mask = np.r_[np.ones(M - 1, bool), np.zeros(len(rest) - 1, bool)]
    poly = np.vstack([old, route[::-1]])
    def state(a_, az, rz):
        return np.vstack([a_[:-1], rest[:-1]]), np.concatenate([az[:-1], rz[:-1]])
    for k in range(18):
        Pk, zk = state(o, zo, zrest); mv.frame(Pk, zk, hl=hl_mask, tint=poly, tint_a=ease((k + 1) / 18))
    for k in range(10):
        t = ease((k + 1) / 10); Pk, zk = state(o, (1 - t) * zo + t * zL, zrest); mv.frame(Pk, zk, hl=hl_mask, tint=poly, tint_a=1)
    for k in range(30):
        t = ease((k + 1) / 30); Pk, zk = state((1 - t) * o + t * r, zL, zrest); mv.frame(Pk, zk, hl=hl_mask, tint=poly, tint_a=1)
    for k in range(12):
        t = ease((k + 1) / 12); Pk, zk = state(r, (1 - t) * zL + t * zc_arc, (1 - t) * zrest + t * zc_rest)
        mv.frame(Pk, zk, hl=hl_mask, tint=poly, tint_a=1 - t)
    if exn['n'] == 0:
        return resample(newP, np.zeros(len(newP)), SP)
    for sp_ in (SP, SP / 2, SP / 4):
        rr = refine(newP, exn, sp_)
        if rr is not None and iso_ok(rr[0], rr[1], A):
            return rr[0], rr[1]
    if iso_ok(newP, zclean, A):
        return newP, zclean
    return newP, newz


# ---------------------------------------------------------------- 4-move
def choose_fourmove(P, z, B, move, Dp, budget=120):
    """try many placements/sizes of the twist; keep the valid one with the best local quality."""
    ex = extract(P, z)
    best = None
    tried = 0
    for plan in plan_fourmove(P, z, ex, B, move, SP):
        tried += 1
        if tried > budget:
            break
        for th in (4 * math.pi, -4 * math.pi):
            Pn, zn, hl, cut = build_curve(P, z, ex, plan, 1, 1, th, SP)
            exn = extract(Pn, zn)
            if not iso_ex(exn, Dp):
                continue
            zc = zprofile(Pn, exn['passes'], exn['total'])
            q = quality(Pn, zc, SP, ex=exn, near=plan['rho'], near_r=8.0)
            sc = q["score"] + 0.01 * plan["Wt"] / SP + 0.0
            if best is None or sc > best[0]:
                best = (sc, plan, th, q['score'])
            break
    if best is None:
        return ex, None, None, -1
    return ex, best[1], best[2], best[3]


def plan_fm(mv, P, z, B, move, Dp):
    best = None
    base = max(LSCALE, scale_of(P, B[0]))
    for k, f in enumerate(SCALES + (2.8, 4.0)):
        P, z, _ = renorm(mv, P, z, B[0], base * f)
        ex, plan, TH, sc = choose_fourmove(P, z, B, move, Dp)
        if plan is not None and (best is None or sc > best[5] + 0.05):
            best = (P, z, ex, plan, TH, sc)
        if plan is not None and sc >= 0.6:
            break
    if best is None:
        raise RuntimeError('4-move not realised')
    if best[0] is not P:
        f = cumlen(best[0])[0][-1] / cumlen(P)[0][-1]
        mv.cam.rescale(P.mean(0), f)
    return best


def finger_mask(Pk, P, hl):
    """highlighted points that are not on the original curve (i.e. the grown fingers)."""
    from scipy.spatial import cKDTree
    d, _ = cKDTree(P).query(Pk)
    return hl & (d > 0.3 * SP)


def do_fourmove2(mv, P, z, B, move, Dp, tag):
    P, z, ex, plan, TH, sc = plan_fm(mv, P, z, B, move, Dp)
    cl = float(plan['clear'][plan['im']])
    say(f'  {tag}: twist quality {sc:.2f} at scale {cumlen(P)[0][-1] / ((90 + 38 * B[0]) * SP):.1f}')
    QLOG.append((tag, '4move-clear', cl / SP, ''))
    plan['hl_edges'] = True
    cm = plan['cm']; Wt = plan['Wt']
    focus = bbox(plan['rho'], cm[None] - Wt, cm[None] + Wt, pad=6 * SP, minhalf=max(1.4 * Wt, 16 * SP))
    if mv.zoom_gain(P, focus) < 1.3:
        focus = None
    else:
        focus = cap_zoom(mv, P, focus, 2.6)
    fwm = 1.0 if focus is not None else 0.0
    # the glow marks only the places that change: around the two finger bases and the disk
    mids = [plan['mids'][0][1], plan['mids'][1][1]]
    rb = max(5.0 * SP, 1.3 * plan['w'])
    def site_mask(Pk_, hl_):
        m = np.zeros(len(Pk_), bool)
        for c_ in mids:
            m |= np.linalg.norm(Pk_ - c_, axis=1) < rb
        m |= np.linalg.norm(Pk_ - cm, axis=1) < 0.8 * Wt
        return m & hl_
    Pk, zk, hl0, cut0 = build_curve(P, z, ex, plan, 0.02, 0.02, 0, SP)
    g0 = site_mask(Pk, hl0)
    for k in range(28):
        g = math.sin(math.pi * min(1.0, (k + 1) / 16)) ** 0.6 if k < 16 else 0.0
        g = max(g, 0.55 * ease((k - 8) / 8))
        mv.frame(Pk, zk, hl=hl0, focus=focus, fw=fwm * ease((k + 1) / 18), glow=g0, glow_a=g,
                 rings=((cm, 0.75 * Wt, ease((k - 10) / 14)),))
    for k in range(32):
        lam = 0.02 + 0.979 * ease((k + 1) / 32)   # stays below 1: the columns appear only through the morph
        Pk, zk, hl, cut = build_curve(P, z, ex, plan, lam, lam, 0, SP)
        fm_ = hl.copy()
        # fingers (the points away from the original edges) are glowing too
        mv.frame(Pk, zk, hl=hl, focus=focus, fw=fwm, glow=site_mask(Pk, hl) | finger_mask(Pk, P, hl),
                 glow_a=0.55 * (1 - ease((k + 1) / 20)), rings=((cm, 0.75 * Wt, 1.0),))
    # the rounded finger tips are re-shaped (a small planar isotopy) into the two columns that will twist
    Pa, za, hla, cuta = build_curve(P, z, ex, plan, 0.999, 0.999, 0, SP)
    Pb, zb, hlb, cutb = build_curve(P, z, ex, plan, 1, 1, 0, SP)
    morph = None
    if TIP_MODE == 'morph':
        from fourmove import morph_prepare
        from geom import intersections
        n0 = len(intersections(Pa)[0])
        for tol in (0.05, 0.2, 0.5):
            at = morph_prepare(Pa, Pb, SP, za, hla, tol=tol)
            if at is None:
                continue
            frames_ = [at(ease((k + 1) / 16)) for k in range(16)]
            if all(len(intersections(F_[0])[0]) == n0 for F_ in frames_):
                morph = frames_
                break
    if morph is not None:
        for (F_, zF, hF) in morph:
            mv.frame(F_, zF, hl=hF, focus=focus, fw=fwm, rings=((cm, 0.75 * Wt, 1.0),))
    if morph is None:
        say('  tip morph not available -> dissolve')
        for k in range(10):
            tb = ease((k + 1) / 10)
            mv.frame(Pa, za, hl=hla, focus=focus, fw=fwm, rings=((cm, 0.75 * Wt, 1.0),),
                     blend=((Pb, zb, hlb, cutb, None), tb))
    rings = ((cm, 0.75 * Wt),)
    for k in range(78):
        th = TH * ease((k + 1) / 78)
        Pk, zk, hl, cut = build_curve(P, z, ex, plan, 1, 1, th, SP)
        mv.frame(Pk, zk, hl=hl, cut=cut, focus=focus, fw=fwm, rings=rings)
    Pn, zn, hl, cut = build_curve(P, z, ex, plan, 1, 1, TH, SP)
    mv.hold(Pn, zn, 12, hl=hl, focus=focus, fw=fwm, rings=rings)
    exn = extract(Pn, zn)
    zn = zprofile(Pn, exn['passes'], exn['total'])
    assert iso_ok(Pn, zn, Dp)
    rr = refine(Pn, extract(Pn, zn), SP)
    if rr is not None and iso_ok(rr[0], rr[1], Dp):
        Pn, zn = rr[0], rr[1]
    return Pn, zn, focus, fwm


# ---------------------------------------------------------------- main
def main():
    global LOGF
    resume = None
    argv = list(sys.argv[1:])
    if '--resume' in argv:
        k = argv.index('--resume'); resume = argv[k + 1]; del argv[k:k + 2]
    args = [a for a in argv if not a.startswith('--')]
    render = '--norender' not in sys.argv
    out = args[0]
    a = int(args[1]) if len(args) > 1 else 1
    b = int(args[2]) if len(args) > 2 else len(steps)
    LOGF = open(out.replace('.mp4', '') + '.log', 'w')
    mv = Movie(out, render=render)
    t0 = time.time()
    B0 = steps[a - 1]['frames'][0][0]
    if resume:
        P, z = pickle.load(open(resume, 'rb'))
        assert iso_ok(P, z, B0), 'resume state does not match'
    else:
        P, z = geom_from(B0)
        st, (P, z) = relax2(P, z, steps=80, sp=SP)
        mv.title = 'Unknotting the 2-cable of the figure-eight knot by 4-moves'
        mv.sub = 'The (2,−1)-cable, 17 crossings. Between the 4-moves, every step is an isotopy that moves one arc above (or below) the whole diagram.'
        mv.right = ''
        mv.hold(P, z, 75)
    jumps = 0
    for si in range(a - 1, b):
        fr = steps[si]['frames']
        end = steps[si]['end']
        n0 = fr[0][0][0]
        B, _, move = fr[0]
        Dp = fr[1][0] if len(fr) > 1 else end
        mv.right = f'{si + 1} / 27      {n0} crossings'
        mv.title = f'Move {si + 1}  ·  4-move'
        mv.sub = 'Bring the two red arcs together, cut them inside the dotted circle, twist by two full turns (four half twists), and reconnect.'
        mv.badge = ('4-move', R.RED)
        if not iso_ok(P, z, B):
            say('state does not match B at step', si + 1, '-> re-layout'); jumps += 1
            P, z = geom_from(B)
        tag = f'{si + 1}.0'
        try:
            P, z, focus, fwm = do_fourmove2(mv, P, z, B, move, Dp, tag)
        except Exception as e:
            say('4-move: re-layout before step', si + 1, repr(e)); jumps += 1
            Pn_, zn_ = geom_from(B)
            Pn_, zn_ = relax2(Pn_, zn_, steps=40, sp=SP)[1]
            mv.crossfade(P, z, Pn_, zn_)
            P, z = Pn_, zn_
            P, z, focus, fwm = do_fourmove2(mv, P, z, B, move, Dp, tag)
        mv.right = f'{si + 1} / 27      {Dp[0]} crossings'
        P, z, q = tidy(mv, P, z, Dp[0], 120, 30, focus, fwm)
        QLOG.append((tag, 'after', q['score'], fmt(q)))
        say(f'  {tag} 4move done: {fmt(q)}')
        for j in range(1, len(fr)):
            Bj, kind, hl = fr[j]
            Aj = fr[j + 1][0] if j + 1 < len(fr) else end
            tag = f'{si + 1}.{j}'
            mv.title = f'Move {si + 1}  ·  {KIND_JP[kind][0]}'
            mv.sub = KIND_JP[kind][1]
            mv.badge = ('isotopy', R.BLUE)
            mv.right = f'{si + 1} / 27      crossings {Bj[0]} → {Aj[0]}'
            if not iso_ok(P, z, Bj):
                say('mismatch before', tag); jumps += 1
                P, z = geom_from(Bj)
            res = do_elementary2(mv, P, z, Bj, Aj, kind, hl, tag)
            focus, fwm = None, 0.0
            if res is None:
                say(f'  {tag}: v2 failed -> v1 fallback')
                try:
                    P, z = do_elementary_v1(mv, P, z, Bj, Aj, kind, hl)
                except Exception as e:
                    say(f'  {tag}: v1 failed {e!r} -> re-layout'); jumps += 1
                    Pn_, zn_ = geom_from(Bj)
                    Pn_, zn_ = relax2(Pn_, zn_, steps=40, sp=SP)[1]
                    mv.crossfade(P, z, Pn_, zn_)
                    P, z = do_elementary_v1(mv, Pn_, zn_, Bj, Aj, kind, hl)
            else:
                P, z, focus, fwm = res
            nn = Aj[0]
            mv.right = f'{si + 1} / 27      {nn} crossings'
            if nn:
                P, z, q = tidy(mv, P, z, nn, 48, 16, focus, fwm)
                QLOG.append((tag, 'after', q['score'], fmt(q)))
                say(f'  {tag} {kind} done: {fmt(q)}')
            else:
                P, z = resample(P, np.zeros(len(P)), SP)
                for k in range(14):
                    mv.frame(P, z, focus=focus, fw=fwm * (1 - ease((k + 1) / 14)))
        say(f'step {si + 1} done: frames {mv.count}, elapsed {time.time() - t0:.0f}s, jumps {jumps}, scale {scale_of(P, max(end[0], 1)):.2f}')
        pickle.dump((P, z), open(out.replace('.mp4', '') + f'_state{si + 1}.pkl', 'wb'))
    if end[0] == 0:
        mv.title = 'The trivial knot'; mv.sub = 'After 27 four-moves, the 2-cable of the figure-eight knot has become the trivial knot.'
        mv.right = '27 / 27      0 crossings'; mv.badge = None
        c = P.mean(0); r = np.linalg.norm(P - c, axis=1).mean()
        area = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
        S_, L_ = cumlen(P); ph = 2 * math.pi * S_[:-1] / S_[-1] * (1 if area > 0 else -1)
        a0 = math.atan2(*(P[0] - c)[::-1])
        circ = c + r * np.stack([np.cos(a0 + ph), np.sin(a0 + ph)], 1)
        for k in range(60):
            t = ease((k + 1) / 60)
            mv.frame((1 - t) * P + t * circ, np.zeros(len(P)))
        mv.hold(circ, np.zeros(len(P)), 90)
    mv.close()
    pickle.dump(QLOG, open(out.replace('.mp4', '') + '_quality.pkl', 'wb'))
    say('total frames', mv.count, 'jumps', jumps, 'time', round(time.time() - t0))


if __name__ == '__main__':
    main()
