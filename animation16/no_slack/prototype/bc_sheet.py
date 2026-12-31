"""bc_sheet.py O K OUT: stills of the last tidying of part K-1, its 4-move, and part K, on one sheet"""
import sys, pickle, subprocess, numpy as np, cv2, os, shutil
O, K, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]; d = '/tmp/tight/st2'; shutil.rmtree(d, ignore_errors=True); os.makedirs(d)
def scenes(k):
    R = pickle.load(open(f'{O}/part_{k:02d}.pkl', 'rb')); lab = lambda r: (r['meta'][0][1] if r.get('meta') else '', r['meta'][2][1] if r.get('meta') else ''); seg = []; i = 0
    while i < len(R):
        j = i
        while j < len(R) and lab(R[j]) == lab(R[i]): j += 1
        seg.append((i, j, lab(R[i])[0])); i = j
    return seg
want = []
sp = scenes(K - 1); a, b, _ = sp[-2]; want += [(K - 1, a), (K - 1, a + (b - a) // 4), (K - 1, (a + b) // 2), (K - 1, a + 3 * (b - a) // 4), (K - 1, b - 1), (K - 1, (sp[-1][0] + sp[-1][1]) // 2)]
for a, b, t in scenes(K):
    if '弧を動かす' in t: want += [(K, a + 12), (K, (a + b) // 2), (K, b - 1)]
    elif '弛み' in t: want += [(K, (a + b) // 2), (K, b - 1)]
    else: want += [(K, a + 20)]
ims = []
for k, f in want:
    fn = f'{d}/{k:02d}_{f:04d}.png'; subprocess.run(['python3', 'render22.py', O, '--still', str(k), str(f), fn, 'ja'], check=True, cwd='/home/claude/w16')
    im = cv2.imread(fn); h, w = im.shape[:2]; im = cv2.resize(im[:, :int(0.76 * w)], (608, 450), interpolation=cv2.INTER_AREA); cv2.putText(im, f'{k}:{f}', (8, 26), cv2.FONT_HERSHEY_SIMPLEX, 0.8, (0, 0, 255), 2); ims.append(im)
c = 6; ims += [np.full_like(ims[0], 255)] * ((-len(ims)) % c); cv2.imwrite(OUT, np.vstack([np.hstack(ims[i:i + c]) for i in range(0, len(ims), c)])); print(len(want), 'stills')
