"""Build the continuous animation of the 27-move unknotting and write an MP4.

usage: python anim_build.py OUT.mp4 [first_step last_step]
"""
import sys, math, pickle, time
import numpy as np
import imageio_ffmpeg
from odraw import Drawing
from geom import extract, zprofile, resample, cumlen, code, relax, seglens, refine, extract_track
from move import plan_reroute, route_through, Raster, resample_open, rest_heights, arc_heights, lifted_heights
from fourmove import plan_fourmove, build_curve
from record import isomorphism
import render as R

FPS = 30
SP = 0.02
steps = pickle.load(open('chain_frames.pkl', 'rb'))
log = open('anim_build.log', 'w')


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True); log.write(s + '\n'); log.flush()


def ease(t):
    t = min(max(t, 0.0), 1.0)
    return t * t * (3 - 2 * t)


def iso_ok(P, z, snap):
    ex = extract(P, z)
    if snap[0] == 0:
        return ex['n'] == 0
    return isomorphism((ex['n'], ex['adj']), (snap[0], snap[1])) is not None


def normalise(P, z, n_cross):
    """scale so that the curve has a manageable number of sample points, then resample."""
    total = cumlen(P)[0][-1]
    target = 2.2 * (90 + 38 * n_cross) * SP
    ex = extract(P, z)
    P = (P - P.mean(0)) * (target / total)
    if ex['n'] == 0:
        return resample(P, z, SP)
    ex2 = extract_track(P, ex)
    rr = refine(P, ex2, SP)
    if rr is None or code(extract(rr[0], rr[1])) != code(ex):
        return P, z
    return rr[0], rr[1]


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
    P, z = normalise(P, z, n)
    ex = extract(P, z)
    return P, zprofile(P, ex['passes'], ex['total'])


class Movie:
    def __init__(self, path):
        self.w = imageio_ffmpeg.write_frames(path, (R.W, R.H), fps=FPS, quality=None, macro_block_size=8,
                                             output_params=['-crf', '27', '-preset', 'medium', '-pix_fmt', 'yuv420p'])
        self.w.send(None)
        self.cam = R.Camera()
        self.count = 0
        self.title = ''; self.sub = ''; self.right = ''

    def frame(self, P, z, hl=None, cut=None, focus=None, fw=0.0, extras=()):
        self.cam.update(P, focus=focus, fw=fw)
        surf, ctx = R.new_frame()
        R.draw_state(ctx, self.cam, P, z, hl=hl, cut=cut, extras=extras)
        R.caption(ctx, self.title, self.sub, self.right)
        self.w.send(R.frame_bytes(surf).tobytes())
        self.count += 1

    def crossfade(self, P1, z1, P2, z2, k=16):
        cam2 = R.Camera(); cam2.update(P2)
        for i in range(k):
            t = ease((i + 1) / k)
            self.cam.update(P1)
            s1, c1 = R.new_frame(); R.draw_state(c1, self.cam, P1, z1)
            s2, c2 = R.new_frame(); R.draw_state(c2, cam2, P2, z2)
            a = R.frame_bytes(s1).astype(np.float32); b = R.frame_bytes(s2).astype(np.float32)
            img = ((1 - t) * a + t * b).astype(np.uint8)
            surf, ctx = R.new_frame()
            R.caption(ctx, self.title, '配置を描き直す（図式は同じ．平面上の配置替え）', self.right)
            cap = R.frame_bytes(surf)
            img[R.H - 92:] = cap[R.H - 92:]
            self.w.send(img.tobytes()); self.count += 1
        self.cam = cam2

    def hold(self, P, z, k, **kw):
        for _ in range(k):
            self.frame(P, z, **kw)

    def close(self):
        self.w.close()


def play_relax(mv, P, z, steps_=12, frames=10):
    st, (Pf, zf) = relax(P, z, steps=steps_, spacing=SP)
    seq = [(P, z)] + st
    # show the relaxation as a short continuous clip (interpolating equal-length states only)
    for k in range(frames):
        t = (k + 1) / frames
        j = min(len(seq) - 1, int(round(t * (len(seq) - 1))))
        mv.frame(seq[j][0], seq[j][1])
    return Pf, zf


KIND_JP = {
    'R1': 'R1：ねじれをほどく',
    'R2': 'R2：重なった2本の弧を外す',
    'R3': 'R3：弧を交点の向こう側へすべらせる',
    'PU-over': '上を通る弧を持ち上げ，別の道に置き直す',
    'PU-under': '下を通る弧を抜き取り，別の道に通し直す',
}


def do_elementary(mv, P, z, B, A, kind, hl):
    ex = extract(P, z)
    plan = plan_reroute(P, z, ex, B, A, kind, hl, SP)
    rest = plan['rest']; old = plan['old_arc']
    a_pt, b_pt = old[0], old[-1]
    a_dir = (old[1] - old[0]); a_dir /= np.linalg.norm(a_dir)
    b_dir = (old[-1] - old[-2]); b_dir /= np.linalg.norm(b_dir)
    zrest = rest_heights(plan, z)
    zold = arc_heights(plan, z)
    found = None
    for div, dil, gr in ((2.0, 1, 3), (3.0, 1, 4), (4.0, 1, 5), (4.0, 0, 3), (6.0, 1, 6), (8.0, 1, 3), (8.0, 0, 4), (8.0, 1, 5), (12.0, 1, 4), (12.0, 0, 3), (16.0, 1, 5)):
        ras = Raster(P, SP, div=div, dil=dil)
        route = route_through(ras, [rest], a_pt, a_dir, plan['gates'], b_pt, b_dir, gate_r=gr)
        if route is None:
            continue
        L = np.sum(np.linalg.norm(np.diff(route, axis=0), axis=1))
        route = resample_open(route, max(8, int(L / SP)))
        zl = lifted_heights(len(route), 0, None, plan['typ'])
        newP = np.vstack([route[:-1], rest[:-1]])
        newz = np.concatenate([zl[:-1], zrest[:-1]])
        if iso_ok(newP, newz, A):
            found = (route, zl, newP, newz); break
    if found is None:
        pickle.dump((P, z, B, A, kind, hl), open(f'fail_elem_{kind}_{len(P)}.pkl', 'wb'))
        raise RuntimeError('no valid route')
    route, zl, newP, newz = found
    M = max(len(route), len(old))
    o = resample_open(old, M); r = resample_open(route, M)
    zo = np.interp(np.linspace(0, 1, M), np.linspace(0, 1, len(zold)), zold)
    zL = lifted_heights(M, 0, None, plan['typ'])
    exn = extract(newP, newz)
    zclean = zprofile(newP, exn['passes'], exn['total'])
    zc_arc = np.interp(np.linspace(0, 1, M), np.linspace(0, 1, len(route) - 1), zclean[:len(route) - 1])
    zc_rest = np.concatenate([zclean[len(route) - 1:], zclean[:1]])
    hl_mask = np.r_[np.ones(M - 1, bool), np.zeros(len(rest) - 1, bool)]
    def state(arc_pts, arc_z, rest_z):
        return np.vstack([arc_pts[:-1], rest[:-1]]), np.concatenate([arc_z[:-1], rest_z[:-1]])
    # highlight
    for k in range(6):
        Pk, zk = state(o, zo, zrest); mv.frame(Pk, zk, hl=hl_mask)
    # lift
    for k in range(10):
        t = ease((k + 1) / 10)
        Pk, zk = state(o, (1 - t) * zo + t * zL, zrest); mv.frame(Pk, zk, hl=hl_mask)
    # slide
    for k in range(26):
        t = ease((k + 1) / 26)
        Pk, zk = state((1 - t) * o + t * r, zL, zrest); mv.frame(Pk, zk, hl=hl_mask)
    # lower
    for k in range(10):
        t = ease((k + 1) / 10)
        Pk, zk = state(r, (1 - t) * zL + t * zc_arc, (1 - t) * zrest + t * zc_rest); mv.frame(Pk, zk, hl=hl_mask)
    exn2 = extract(newP, newz)
    if exn2['n'] == 0:
        return resample(newP, np.zeros(len(newP)), SP)
    for sp_ in (SP, SP / 2, SP / 4):
        rr = refine(newP, exn2, sp_)
        if rr is not None and iso_ok(rr[0], rr[1], A):
            return rr[0], rr[1]
    if iso_ok(newP, zclean, A):
        return newP, zclean
    assert iso_ok(newP, newz, A), 'state after move does not match'
    return newP, newz


def do_fourmove(mv, P, z, B, move, Dp):
    ex = extract(P, z)
    chosen = None
    for plan in plan_fourmove(P, z, ex, B, move, SP):
        for th in (4 * math.pi, -4 * math.pi):
            Pn, zn, hl, cut = build_curve(P, z, ex, plan, 1, 1, th, SP)
            if iso_ok(Pn, zn, Dp):
                chosen = (plan, th); break
        if chosen:
            break
    if chosen is None:
        raise RuntimeError('4-move not realised')
    plan, TH = chosen
    plan['hl_edges'] = True
    w = plan['w']
    cm = plan['cm']
    rad = max(plan['Wt'], 4 * w)
    focus = (cm - 2.5 * rad, cm + 2.5 * rad)
    # highlight the two edges
    for k in range(18):
        Pk, zk, hl, cut = build_curve(P, z, ex, plan, 0.02, 0.02, 0, SP); mv.frame(Pk, zk, hl=hl)
    for k in range(32):
        lam = 0.02 + 0.98 * ease((k + 1) / 32)
        Pk, zk, hl, cut = build_curve(P, z, ex, plan, lam, lam, 0, SP)
        mv.frame(Pk, zk, hl=hl, focus=focus, fw=0.6 * ease((k + 1) / 32))
    def ring(ctx, cam, cm=cm, w=w, Wt=plan['Wt']):
        q = cam.T(np.array([cm]))[0]
        R_ = 0.75 * Wt * cam.s
        ctx.set_source_rgb(*R.RED); ctx.set_line_width(1.4); ctx.set_dash([5, 4])
        ctx.arc(q[0], q[1], R_, 0, 2 * math.pi); ctx.stroke(); ctx.set_dash([])
    for k in range(78):
        th = TH * ease((k + 1) / 78)
        Pk, zk, hl, cut = build_curve(P, z, ex, plan, 1, 1, th, SP)
        mv.frame(Pk, zk, hl=hl, cut=cut, focus=focus, fw=0.6, extras=(ring,))
    Pn, zn, hl, cut = build_curve(P, z, ex, plan, 1, 1, TH, SP)
    mv.hold(Pn, zn, 10, hl=hl, focus=focus, fw=0.6, extras=(ring,))
    exn = extract(Pn, zn)
    zn = zprofile(Pn, exn['passes'], exn['total'])
    assert iso_ok(Pn, zn, Dp)
    rr = refine(Pn, extract(Pn, zn), SP)
    if rr is not None and iso_ok(rr[0], rr[1], Dp):
        Pn, zn = rr[0], rr[1]
    # zoom out while relaxing
    pickle.dump((Pn, zn, Dp), open('pre_relax.pkl', 'wb'))
    st, (Pf, zf) = relax(Pn, zn, steps=48, spacing=SP)
    seq = [(Pn, zn)] + st
    for k in range(24):
        j = min(len(seq) - 1, int(round((k + 1) / 24 * (len(seq) - 1))))
        mv.frame(seq[j][0], seq[j][1], focus=focus, fw=0.6 * (1 - ease((k + 1) / 24)))
    return Pf, zf


def main():
    out = sys.argv[1]
    a = int(sys.argv[2]) if len(sys.argv) > 2 else 1
    b = int(sys.argv[3]) if len(sys.argv) > 3 else len(steps)
    mv = Movie(out)
    t0 = time.time()
    B0 = steps[a - 1]['frames'][0][0]
    P, z = geom_from(B0)
    st, (P, z) = relax(P, z, steps=40, spacing=SP)
    mv.title = '8の字結び目の 2-cable を 4-move で自明化する'
    mv.sub = '(2,−1)-cable，17交点．4-move の間の変形は，図式全体の上（下）を弧が通る連続的なイソトピー'
    mv.right = ''
    mv.hold(P, z, 60)
    jumps = 0
    for si in range(a - 1, b):
        fr = steps[si]['frames']
        end = steps[si]['end']
        n0 = fr[0][0][0]
        B, _, move = fr[0]
        Dp = fr[1][0] if len(fr) > 1 else end
        mv.right = f'{si + 1} / 27'
        mv.title = f'第 {si + 1} 手　4-move'
        mv.sub = '赤い2本の弧を近づけ，点線の円の中で切って2回転ひねり，つなぎ直す（半ひねり4回）'
        if not iso_ok(P, z, B):
            say('state does not match B at step', si + 1, '-> re-layout'); jumps += 1
            P, z = geom_from(B)
        P, z = normalise(P, z, n0)
        try:
            P, z = do_fourmove(mv, P, z, B, move, Dp)
        except Exception as e:
            say('4-move: re-layout before step', si + 1, repr(e)); jumps += 1
            Pn_, zn_ = geom_from(B)
            Pn_, zn_ = relax(Pn_, zn_, steps=16, spacing=SP)[1]
            mv.crossfade(P, z, Pn_, zn_)
            P, z = Pn_, zn_
            try:
                P, z = do_fourmove(mv, P, z, B, move, Dp)
            except Exception as e2:
                say('4-move failed even after re-layout', si + 1, repr(e2))
                P, z = geom_from(Dp)
        for j in range(1, len(fr)):
            Bj, kind, hl = fr[j]
            Aj = fr[j + 1][0] if j + 1 < len(fr) else end
            mv.title = f'第 {si + 1} 手　{KIND_JP[kind]}'
            mv.sub = f'交点 {Bj[0]} → {Aj[0]}'
            if not iso_ok(P, z, Bj):
                say('mismatch before', si + 1, j); jumps += 1
                pickle.dump((P, z, Bj), open('fail_mismatch.pkl', 'wb'))
                P, z = geom_from(Bj)
            done_ = False
            for attempt in range(2):
                try:
                    P, z = do_elementary(mv, P, z, Bj, Aj, kind, hl)
                    done_ = True
                    break
                except Exception as e:
                    say('elementary attempt', attempt + 1, 'failed', si + 1, j, kind, repr(e), '-> relax and retry')
                    if attempt < 1:
                        P, z = play_relax(mv, P, z, steps_=60, frames=14)
            if not done_:
                say('elementary: re-layout of the same diagram before', si + 1, j, kind); jumps += 1
                Pn_, zn_ = geom_from(Bj)
                Pn_, zn_ = relax(Pn_, zn_, steps=16, spacing=SP)[1]
                mv.crossfade(P, z, Pn_, zn_)
                P, z = Pn_, zn_
                try:
                    P, z = do_elementary(mv, P, z, Bj, Aj, kind, hl)
                except Exception as e:
                    say('elementary failed even after re-layout', si + 1, j, kind, repr(e))
                    P, z = geom_from(Aj) if Aj[0] else (P, z)
            nn = Aj[0]
            if nn:
                P, z = normalise(P, z, nn)
                P, z = play_relax(mv, P, z, steps_=12, frames=8)
        say(f'step {si + 1} done: frames {mv.count}, elapsed {time.time() - t0:.0f}s, jumps {jumps}')
    # final: relax the unknot into a round circle
    if end[0] == 0:
        mv.title = '自明な結び目'; mv.sub = '27回の 4-move で，8の字結び目の 2-cable は自明な結び目になった'; mv.right = '27 / 27'
        for k in range(60):
            c = P.mean(0); r = np.linalg.norm(P - c, axis=1).mean()
            ang = np.linspace(0, 2 * math.pi, len(P), endpoint=False)
            # orient the target circle like the curve
            area = 0.5 * np.sum(P[:, 0] * np.roll(P[:, 1], -1) - np.roll(P[:, 0], -1) * P[:, 1])
            if area < 0:
                ang = -ang
            S_, L_ = cumlen(P); ph = 2 * math.pi * S_[:-1] / S_[-1] * (1 if area > 0 else -1)
            a0 = math.atan2(*(P[0] - c)[::-1])
            circ = c + r * np.stack([np.cos(a0 + ph), np.sin(a0 + ph)], 1)
            t = ease((k + 1) / 60)
            mv.frame((1 - t) * P + t * circ, np.zeros(len(P)))
        mv.hold((circ), np.zeros(len(P)), 75)
    mv.close()
    say('total frames', mv.count, 'jumps', jumps, 'time', round(time.time() - t0))


if __name__ == '__main__':
    main()
