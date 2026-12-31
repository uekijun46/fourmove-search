"""fix_own.py DIR: frames in which the moving arc crosses itself are taken out (a hook at an end of the arc that turns over between
two frames; the frames before and after show the arc without a crossing of its own).  Not in the Reidemeister I scene, where the
crossing of the kink is the arc's own.  At most 2 frames in a row are taken out; more are reported and left."""
import sys, pickle, numpy as np, os
sys.path.insert(0, '/home/claude/w16'); import fastgeom, render20 as X
D = sys.argv[1]; tot = 0
for k in range(18):
    f = f'{D}/part_{k:02d}.pkl'; p = pickle.load(open(f, 'rb')); bad = []
    for i, r in enumerate(p):
        if r.get('mode') in ('front', 'behind') and r['hl'] is not None and 'R1' not in r['meta'][0][0]:
            P = r['P'].astype(float); z = r['z'].astype(float); hl = X.mask(r['hl'], len(P)); P, z, (hl, _, _) = X.prepare(r, P, z, [hl, None, None], r['s'])
            I, T, J, U = fastgeom.intersections(P)
            if (hl[I] & hl[J]).any():
                bad.append(i)
    if not bad:
        continue
    runs = []; 
    for i in bad:
        if runs and i == runs[-1][-1] + 1: runs[-1].append(i)
        else: runs.append([i])
    drop = [i for r_ in runs if len(r_) <= 2 for i in r_]; left = [r_ for r_ in runs if len(r_) > 2]
    print(f'part {k}: frames with a crossing of the moving arc with itself {bad}; taken out {drop}; left {left}')
    if drop:
        p = [r for i, r in enumerate(p) if i not in set(drop)]; pickle.dump(p, open(f + '.tmp', 'wb'), protocol=5); os.replace(f + '.tmp', f); tot += len(drop)
print('frames taken out:', tot)
