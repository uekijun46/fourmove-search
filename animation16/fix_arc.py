"""the arc that moves before move 10 (first arc move): the segment next to its first end moves with it, so it belongs to the arc, too"""
import pickle, sys, numpy as np
f = f'{sys.argv[1]}/part_10.pkl'; p = pickle.load(open(f, 'rb')); c = 0
for r in p:
    if r['mode'] == 'front' and r['meta'][2][0].startswith('arc move 1 of 5') and r['hl'] is not None:
        n = len(r['P'])
        for key in ('hl', 'glow'):
            if r[key] is not None:
                m = np.unpackbits(r[key], count=n); assert not m[0] or m[1] == 1
                if m[0]:
                    m[n - 1] = 1; r[key] = np.packbits(m); c += key == 'hl'
pickle.dump(p, open(f, 'wb')); print('frames changed:', c)
