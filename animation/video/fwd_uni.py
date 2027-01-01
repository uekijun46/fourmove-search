"""fwd_uni.py RUN K OUT: the pictures before and after every arc move of part K, from a trial of part K in which nothing is tidied
between the arc moves and the rest stays where it is (NOTIDY=1, SETTLE=0).  The trial starts from the state of the run RUN before
part K, so the first picture is the picture at which the run has arrived, and the arcs are planned as the generator plans them.

OUT has the format of reverse_arcs.py (pics: X_r, ..., X_0 in the coordinates of X_r, times the factor g), for union.py (room for all
pictures) and switch_ends.py (the ends of the arcs).  OUT also holds the tidy picture before the 4-move of the trial ('tidy'): the
tidying before the 4-move ends there (as 'pics_before' of the file of union.py; see chain_bc5.py).

Every picture must have the outer face that the reference run has at this place (facesig.py).  If an arc was laid round the other
side of the diagram, the trial is made again with a line that the route of this arc may not cross (FWALLS of anim_local.py)."""
import sys, os, pickle, subprocess, shutil, re, numpy as np
RUN, K, OUT = sys.argv[1], int(sys.argv[2]), sys.argv[3]; REF = os.environ.get('REF', 'reference_run'); HERE = os.path.dirname(os.path.abspath(__file__)); kk = '%02d' % K
import bclib as B, facesig as FS
from scipy.spatial import cKDTree
BASE = dict(TIDY='local', WMIN='0.0', LOC0='4', LOC1='9', REP='2.7', FILL='0', TDUMP='1', NOTIDY='1', SETTLE='0', ADUMP='1')
extra = {k: os.environ[k] for k in ('TPX', 'BACKN') if k in os.environ}
R = pickle.load(open(f'{REF}/part_{kk}.pkl', 'rb')); sc = [s for s in B.runs(R) if s[0] == 'Reidemeister']; r = len(sc)
want = [FS.sig(R[sc[0][1]]['P'], R[sc[0][1]]['z'])] + [FS.sig(R[s[2] - 1]['P'], R[s[2] - 1]['z']) for s in sc]        # before the first arc move, and after every arc move
TR = OUT + '.trial'; walls = {}; bad = re.compile(r'SWING|: new layout|spread the diagram|refused|Traceback|NOT the expected')
def fit(A_, B_):
    """a, b with a A_ + b on the curve B_ (most of the points: the two pictures differ in an arc); the share of A_ that lies within 0.1 SP is as large as possible"""
    D = B.dense(B_, 12); tr = cKDTree(D); best = None
    for b0 in (np.zeros(2), B_.mean(0) - A_.mean(0), B_.min(0) - A_.min(0), B_.max(0) - A_.max(0)):
        a, b = 1.0, np.array(b0, float)
        for it in range(60):
            d, i = tr.query(a * A_ + b); m = d <= np.sort(d)[int(0.5 * len(A_))]; x, y = A_[m], D[i[m]]; xm, ym = x.mean(0), y.mean(0); a = float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum()); b = ym - a * xm
        for it in range(30):                                        # then only with the points that lie on the other curve
            d, i = tr.query(a * A_ + b); m = d <= max(0.0006, np.sort(d)[int(0.25 * len(A_))]); x, y = A_[m], D[i[m]]; xm, ym = x.mean(0), y.mean(0); a = float(((x - xm) * (y - ym)).sum() / ((x - xm) ** 2).sum()); b = ym - a * xm
        d = tr.query(a * A_ + b)[0]; v = (float((d < 0.002).mean()), a, b, float(np.sort(d)[int(0.4 * len(A_))]))
        if best is None or v[0] > best[0]: best = v
    return best[1], best[2], best[3]
for attempt in range(r + 2):
    if os.path.exists(TR): shutil.rmtree(TR)
    os.makedirs(TR)
    for f in os.listdir(RUN):
        m = re.match(r'(state|factor)_(\d+)\.(pkl|txt)$', f)
        if m and (int(m.group(2)) < K or (m.group(1) == 'factor' and int(m.group(2)) == K)): shutil.copy(f'{RUN}/{f}', TR)
    if os.environ.get('START'):                                     # the trial starts from the first picture of a file of union.py (the picture of the run with room): the arcs are planned where they have room
        u0 = pickle.load(open(os.environ['START'], 'rb')); X, zX = np.asarray(u0['pics'][-1][0], float) / u0['g'], np.asarray(u0['pics'][-1][1], float)
        st = list(pickle.load(open(f'{TR}/state_{K - 1:02d}.pkl', 'rb'))); Pold = np.asarray(st[0], float); gK = float(open(f'{TR}/factor_{kk}.txt').read().replace('np.float64(', '').replace(')', ''))
        cen = lambda Pk: (lambda Q_, d_: ((Q_[:-1] + Q_[1:]) / 2 * d_[:, None]).sum(0) / d_.sum())(np.vstack([Pk, Pk[:1]]), np.linalg.norm(np.diff(np.vstack([Pk, Pk[:1]]), axis=0), axis=1))
        assert FS.sig(X, zX) == FS.sig(Pold, np.asarray(st[1], float)), 'the picture of the file is not the picture of the run (diagram or outer face)'
        Pn = X * gK; Pn = Pn + (cen(Pold) - cen(Pn)); st[0] = Pn.astype(st[0].dtype); st[1] = zX.astype(st[1].dtype); pickle.dump(tuple(st), open(f'{TR}/state_{K - 1:02d}.pkl', 'wb'))
        if attempt == 0: print('the trial starts from the picture of %s (length %.0f -> %.0f SP)' % (os.environ['START'], np.linalg.norm(np.diff(np.vstack([Pold, Pold[:1]]), axis=0), axis=1).sum() / gK / 0.02, np.linalg.norm(np.diff(np.vstack([Pn, Pn[:1]]), axis=0), axis=1).sum() / gK / 0.02), flush=True)
    pickle.dump(walls, open(OUT + '.fwalls', 'wb'))
    env = {k: v for k, v in os.environ.items() if k not in ('BACK', 'PRES', 'NOTIDY', 'SETTLE', 'GLOBADJ', 'STOP', 'REVG', 'BCMODE', 'PENDWAY')} | BASE | extra | dict(FWALLS=OUT + '.fwalls')
    p = subprocess.run(['python3', f'{HERE}/anim_local.py', TR, str(K)], env=env, capture_output=True, text=True); log = p.stdout + p.stderr; open(OUT + '.log', 'w').write(log)
    why = sorted(set(bad.findall(log)))
    td = pickle.load(open(f'{TR}/tdump_{kk}.pkl', 'rb')) if os.path.exists(f'{TR}/tdump_{kk}.pkl') else []; pre = [t for t in td if t['kind'] == 'pre']; post = [t for t in td if t['kind'] == 'post']
    if len(pre) != r or len(post) != r: print('the trial of part %d failed before all arc moves were made: %s' % (K, why or log.strip().split('\n')[-1][:200])); sys.exit(1)
    if p.returncode or why: print('   (the trial failed after the arc moves, in the scene of the 4-move: %s; the pictures of the arc moves are used)' % (why or p.returncode), flush=True)
    ip = max(i for i, t in enumerate(td) if t['kind'] == 'post'); tidy = next((t for t in td[ip + 1:] if t['kind'] in ('tidy', 'pre4')), post[-1]); g = post[-1]['g']
    sg = [FS.sig(pre[0]['P'], pre[0]['z'])] + [FS.sig(t['P'], t['z']) for t in post]; ok = [a == b for a, b in zip(sg, want)]
    print('try %d: outer face as in the reference run: before the arc moves %s; after the arc moves %s' % (attempt + 1, ok[0], ok[1:]), flush=True)
    assert ok[0], 'the picture before the first arc move has not the outer face of the reference run'
    if all(ok): break
    i = ok.index(False); assert i not in walls, 'arc move %d: the outer face is wrong also with the line' % i             # arc move i (1, 2, ...)
    a, b, e = fit(pre[i - 1]['P'], post[i - 1]['P']); assert e < 0.004, 'arc move %d: the pictures before and after do not fit (%.4f)' % (i, e)
    w = FS.wall_for(a * pre[i - 1]['P'] + b, post[i - 1]['P'], post[i - 1]['z'], want[i]); walls[i] = (w - b) / a * pre[i - 1]['g']        # in the coordinates of the frame before the arc move
    print('   arc move %d went round the other side of the diagram: a line from the diagram to infinity is given to the router' % i, flush=True)
else: print('not reached'); sys.exit(1)
# all pictures in the coordinates of the last one
pics = [(post[-1]['P'], post[-1]['z'])]; acc = (1.0, np.zeros(2)); errs = []
for i in range(r, 0, -1):
    a, b, e = fit(pre[i - 1]['P'], post[i - 1]['P']); errs.append(e); assert e < 0.002, 'arc move %d: the pictures before and after do not fit (%.4f)' % (i, e); acc = (acc[0] * a, acc[0] * b + acc[1]); pics.append((acc[0] * pre[i - 1]['P'] + acc[1], pre[i - 1]['z']))
    if i > 1: assert np.abs(pre[i - 1]['P'].shape[0] - post[i - 2]['P'].shape[0]) == 0 and np.abs(pre[i - 1]['P'] - post[i - 2]['P']).max() < 1e-9, 'the picture changed between two arc moves'
on = [100 * (cKDTree(B.dense(pics[0][0], 12)).query(p[0])[0] < 0.1 * 0.02).mean() for p in pics]
print('pictures X_%d, ..., X_0: %s points; on X_%d (within 0.1 SP): %s %%; fits %s' % (r, [len(p[0]) for p in pics], r, ' '.join('%.0f' % v for v in on), ' '.join('%.4f' % e for e in errs)))
pickle.dump(dict(K=K, src=RUN, g=g, stop=0, pics=[(P * g, z) for P, z in pics], tidy=(tidy['P'] * g, tidy['z']), tidy_kind=tidy['kind'], walls=sorted(walls)), open(OUT, 'wb'), protocol=5)
print('written', OUT, '(lines for the arc moves %s; tidy picture before the 4-move: %s)' % (sorted(walls), tidy['kind']))
