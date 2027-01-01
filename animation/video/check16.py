"""Compare the frames of the animation of the 16 moves with the certificate.     python3 check21.py WORKDIR

The diagram of a frame is read off the drawn curve (its self-intersections; the higher strand is over).  The program checks that
D_1 and the diagrams after all isotopies and all 4-moves of chain16.pkl (made from results/explicit/ex16.txt) occur
among the frames in this order; that the diagram is the same in all frames between two such moves; and that in the frames of the
4-moves the curve is cut only while the band turns.  The introduction is checked as in check_animation.py."""
import sys, os, pickle
import fastgeom
import numpy as np
from embed_arcs import simple
from geom import extract
from check_steps import code, closure

work = sys.argv[1]; C = pickle.load(open('chain16.pkl', 'rb'))


def diagram(r):
    ex = extract(r['P'].astype(float), r['z'].astype(float)); return code((ex['n'], ex['adj'])) if ex['n'] else (0,)


snap = lambda s: code((s[0], s[1])) if s[0] else (0,)
goal = [('D_1', snap(C['steps'][0]['arcs'][0][0] if C['steps'][0]['arcs'] else C['steps'][0]['twist'][0]))]
for i, s in enumerate(C['steps'], 1):
    A = [a[0] for a in s['arcs']] + [s['twist'][0]]
    goal += [(f'move {i}, isotopy {j}', snap(x)) for j, x in enumerate(A[1:], 1)] + [(f'move {i}', snap(s['end']))]
goal += [(f'last {j}', snap(b[0])) for j, b in enumerate(C['last'][1:], 1)] + [('the end', snap(C['end']))]
parts = sorted(f for f in os.listdir(work) if f.startswith('part_') and f.endswith('.pkl')); assert len(parts) == 18, len(parts)
k = -1; frames = fades = other = cuts = swaps = expl = selfx = 0; fig8 = code(closure([1, -2, 1, -2]))
for p, f in enumerate(parts):
    for t, r in enumerate(pickle.load(open(f'{work}/{f}', 'rb'))):
        frames += 1
        if r.get('explain'):                                       # the scene with two strands (explain21.py)
            assert p == 0; expl += 1; continue
        if 'blend' in r:
            fades += 1; assert p == 0, ('cross-fade', p, t); continue
        if r['cut'] is not None and np.unpackbits(r['cut']).any():
            cuts += 1; assert r['rings']; continue
        if 'z2' in r:                                              # both crossings are being changed
            assert r['marks'] and len(r['marks']) == 2; swaps += 1; continue
        if r['tint'] is not None and r['hl'] is not None and 'middle' not in r['meta'][0][0]:      # the moving arc is simple
            n = len(r['P']); m = int(np.unpackbits(r['hl'], count=n).sum()); selfx += not simple(r['P'][:m + 1].astype(float))
        d = diagram(r)
        if p == 0 and k < 0 and d == fig8:
            continue
        if k + 1 < len(goal) and d == goal[k + 1][1] and (k < 0 or d != goal[k][1]):
            k += 1; continue
        if k >= 0 and d == goal[k][1]:
            while k + 1 < len(goal) and goal[k + 1][1] == goal[k][1]:       # two moves with the same diagram before and after
                k += 1
            continue
        other += 1; assert r['tint'] is not None or r['hl'] is not None or r['rings'], ('unexpected diagram', p, t, k, goal[min(k + 1, len(goal) - 1)][0], d[0] if d else None)
print(f'{k + 1} of {len(goal)} diagrams found in this order; {frames} frames ({frames / 30 / 60:.2f} min): {fades} cross-faded (introduction), {expl} in the scene with two strands, '
      f'{cuts} with the band cut, {swaps} with two crossings being changed, {other} in the middle of a motion')
print('frames in which a moving arc meets itself:', selfx)
sys.exit(0 if k + 1 == len(goal) and not selfx else 1)
