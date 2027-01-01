"""regen_all.py SRC DST [k=v ...]: all parts of the run SRC made again in DST with the settings of SRC/chain.json and the extra settings given
(the states do not depend on the speed of the motions, so the chain of the parts stays the same; this is checked)"""
import sys, os, json, shutil, subprocess, pickle, numpy as np
SRC, DST = sys.argv[1], sys.argv[2]; extra = dict(a.split('=', 1) for a in sys.argv[3:]); os.chdir('/home/claude/w16')
BASE = dict(TIDY='local', WMIN='0.0', LOC0='4', LOC1='9', REP='2.7', FILL='0', TDUMP='1'); S = json.load(open(f'{SRC}/chain.json'))
if os.path.exists(DST): shutil.rmtree(DST)
shutil.copytree(SRC, DST); first = int(os.environ.get('FIRSTK', min(int(k) for k in S['envs']))); last = int(os.environ.get('LASTK', 17))
for k in range(first, last + 1):
    e = dict(S['envs'].get(str(k), {}))
    if k == 10 and os.path.exists('/tmp/tight/chain3/pendway_10.pkl'): e['PENDWAY'] = '/tmp/tight/chain3/pendway_10.pkl'
    for f in (f'{DST}/state_{k:02d}.pkl', f'{DST}/part_{k:02d}.pkl', f'{DST}/factor_{k + 1:02d}.txt', f'{DST}/tdump_{k:02d}.pkl'):
        if os.path.exists(f): os.remove(f)
    env = {a: b for a, b in os.environ.items() if a not in ('BACK', 'PRES', 'NOTIDY', 'SETTLE', 'GLOBADJ')} | BASE | e | extra
    r = subprocess.run(['python3', '/tmp/tight/anim_local.py', DST, str(k)], env=env, capture_output=True, text=True); open(f'{DST}/regen_{k:02d}.log', 'w').write(r.stdout + r.stderr)
    a, b = pickle.load(open(f'{SRC}/state_{k:02d}.pkl', 'rb')), pickle.load(open(f'{DST}/state_{k:02d}.pkl', 'rb')) if os.path.exists(f'{DST}/state_{k:02d}.pkl') else None
    arr = lambda s: [v for v in (s.values() if isinstance(s, dict) else s) if isinstance(v, np.ndarray)]
    same = b is not None and all(x.shape == y.shape and np.abs(x - y).max() < 1e-3 for x, y in zip(arr(a), arr(b)))
    print('part %2d: %s, frames %d -> %d, state %s' % (k, 'ok' if r.returncode == 0 else 'FAILED', len(pickle.load(open(f'{SRC}/part_{k:02d}.pkl', 'rb'))), len(pickle.load(open(f'{DST}/part_{k:02d}.pkl', 'rb'))) if os.path.exists(f'{DST}/part_{k:02d}.pkl') else -1, 'same' if same else 'DIFFERENT'), flush=True)
    if r.returncode or not same: sys.exit(1)
