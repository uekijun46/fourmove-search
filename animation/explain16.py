"""What a 4-move on two half twists is: a short scene with two strands, inserted in the introduction.   python3 explain21.py WORKDIR"""
import sys, math, pickle
import numpy as np
import anim_explicit as X
from anim_explicit import ease, RED

T1 = ('What a 4-move is', '4-move とは')
S0 = ('A 4-move adds four half twists to two strands. Here: two half twists; the color of a disk is the color of the strand on top.', '2 本の紐に半ひねりを 4 個加える操作（向きはどちらでもよい）．ここでは，半ひねりが 2 個ある．丸の色は，上を通る紐の色')
S1 = ('Cut the strands at one end, turn this end by two full turns (four half twists), and reconnect.', '片端で切り，その端を 2 回転（半ひねり 4 個）させて，つなぎ直す')
S2 = ('The result has two half twists of the other sign: only the strands on top have changed at both crossings (disks: red, blue → blue, red).', '結果は，逆向きの半ひねり 2 個．はじめと比べると，2 つの交点の上下が入れ替わっただけである（丸の色：赤・青 → 青・赤）')
S3 = (('If we follow the knot, the two strands may run in the same direction: a parallel 4-move.', '結び目に沿って進むと，2 本の紐は同じ向きのことがある：平行な 4-move'),
      ('Or they may run in opposite directions: an antiparallel 4-move. (Arrows: direction along the knot.)', '逆向きのこともある：反平行な 4-move（矢印は，結び目に沿った向き）'))
CAM = (np.array([0.0, 0.0]), 205.0)


def curve(spin):
    x = np.unique(np.r_[np.linspace(-4.2, 4.2, 60), np.linspace(-1.3, 1.3, 128)]); q = np.clip((x + 1.3) / 2.6, 0, 1); ph = math.pi * (2 - 4 * spin) * q; y, z = 0.62 * np.cos(ph), 0.95 * np.sin(ph)
    ib = int(np.searchsorted(x, 1.3 - 1e-12)); gap = 0 < spin < 1 and abs(y[ib] - 0.62) > 0.07
    if 0 < spin < 1:
        y = np.where(x > 1.3 + 1e-12, 0.62, y); z = np.where(x > 1.3 + 1e-12, 0.0, z)
    P, Z, hl, cut = [], [], [], []
    for s, out in ((1, [(60, 0.62), (60, 40), (-60, 40), (-60, -0.62)]), (-1, [(62, -0.62), (62, -44), (-64, -44), (-64, 0.62)])):
        Q = np.stack([x, s * y], 1); w = s * z; c = np.zeros(len(Q), bool)
        if gap:
            Q = np.insert(Q, ib + 1, [1.3, s * 0.62], 0); w = np.insert(w, ib + 1, 0.0); c = np.zeros(len(Q), bool); c[ib] = True
        P += [Q, np.array(out, float)]; Z += [w, np.zeros(4)]; hl += [(Q[:, 0] > -1.35) & (Q[:, 0] < 1.35), np.zeros(4, bool)]; cut += [c, np.zeros(4, bool)]
    sec = np.arange(len(np.vstack(P))) >= len(P[0]) + 4
    return np.vstack(P), np.concatenate(Z), np.concatenate(hl), np.concatenate(cut), sec


def main(work):
    fn = f'{work}/part_00.pkl'; rec = [r for r in pickle.load(open(fn, 'rb')) if not r.get('explain')]
    k = next(i for i, r in enumerate(rec) if 'ここから' in r['meta'][1][1]); base = rec[k]; mv = X.Recorder(); mv.cam.c, mv.cam.s = CAM; mv.badge = None; out = []
    mv.title = T1; mv.right = ('', '')
    def add(spin, sub, marks=0.0, after=False, z=None, mix=None):
        P, zz, hl, cut, sec = curve(spin); mv.sub = sub; r = mv.body(P, zz, hl, cut if cut.any() else None); r['c'], r['s'] = CAM[0].copy(), CAM[1]
        r.update(glow_a=0.0, tint=None, tint_a=0.0, rings=[], meta=mv.meta(), inset=0.0, explain=True, hl2=np.packbits(sec & hl))
        if marks:
            r['marks'] = [(np.array([x, 0.0]), 0.26, marks, u) for x, u in ((-0.65, 1), (0.65, 2))]; r['after'] = after
        out.append(r); return r
    def fade(a, b, n=18):
        for j in range(n):
            r = {q: v for q, v in a.items() if q not in ('marks', 'arrows')}; r['meta'] = (b if a is base else a)['meta']; r['blend'] = ({q: b[q] for q in ('P', 'z', 'hl', 'cut', 'glow', 'c', 's', 'hl2') if q in b}, ease((j + 1) / n)); r['explain'] = True; out.append(r)
    first = add(0.0, S0); out.pop(); fade(base, first)
    for j in range(130): add(0.0, S0, marks=max(0.0, min(1.0, (j - 40) / 12, (130 - j) / 12)))
    for _ in range(24): add(0.0, S1)
    for j in range(120): add(ease((j + 1) / 120), S1)
    for j in range(150): add(1.0, S2, marks=min(1.0, (j + 1) / 14, (150 - j) / 12), after=True)
    for a in (0, 1):                                                 # the directions of the two strands
        for j in range(105):
            al = min(1.0, (j + 1) / 12, (105 - j) / 10); q = add(1.0, S3[a])
            q['arrows'] = [((x, y * 0.62), (d, 0.0), c, al) for x in (-2.1, 2.1) for y, d, c in ((1 if x > 0 else 1, 1, 1), (-1, -1 if a else 1, 2))]
    fade({q: v for q, v in out[-1].items() if q != 'arrows'}, base)
    pickle.dump(rec[:k] + out + rec[k:], open(fn, 'wb'), protocol=5); print(len(out), 'frames inserted at', k)


main(sys.argv[1])
