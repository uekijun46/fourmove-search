"""qscan.py O RAW [step]: spacing of every frame (strand to strand, crossing to strand, crossing angle), per scene the worst frame"""
import sys, pickle, numpy as np, os
sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
from multiprocessing import Pool
from anim_tight import SP
from quality import quality
import bclib as B
O, RAW = sys.argv[1], sys.argv[2]; STEP = int(sys.argv[3]) if len(sys.argv) > 3 else 2
def one(k):
    fn = f'{RAW}/factor_{k:02d}.txt'
    if not os.path.exists(fn): return k, None
    g = float(open(fn).read().split()[0]); R = pickle.load(open(f'{O}/part_{k:02d}.pkl', 'rb')); out = []
    for s in B.runs(R):
        rows = []
        for f in range(s[1], s[2], STEP):
            r = R[f]
            try: q = quality(np.asarray(r['P'], float), np.asarray(r['z'], float), SP * g); rows.append((f, q['dss'], q['dx'], q['ang']))
            except Exception as e: rows.append((f, -1, -1, -1))
        a = np.array(rows); out.append((s[0], s[1], s[2], a))
    return k, out
if __name__ == '__main__':
    res = dict(Pool(4).map(one, range(18))); pickle.dump(res, open(f'/tmp/qscan_{os.path.basename(O)}.pkl', 'wb'))
    for k in range(18):
        if res[k] is None: print(k, 'no factor'); continue
        for name, a0, a1, a in res[k]:
            i = a[:, 1].argmin(); j = a[:, 2].argmin(); l = a[:, 3].argmin()
            flag = ' <--' if (a[i, 1] < 0.55 or a[j, 2] < 0.55) else ''
            print('%2d %-22s %4d-%4d  dss %.2f @%d  dx %.2f @%d  ang %.0f @%d  errors %d%s' % (k, name[:22], a0, a1, a[i, 1], a[i, 0], a[j, 2], a[j, 0], a[l, 3], a[l, 0], (a[:, 1] < 0).sum(), flag))
