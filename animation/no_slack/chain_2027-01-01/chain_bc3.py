"""chain_bc.py W [FIRST]: the whole animation with the adjustment in advance (parts FIRST..17; the parts before must be there).

For a part K with two or more arc moves:
  1. part K is made once with tidyings in a trial folder (from the state before it);
  2. reverse_arcs.py, union.py: the pictures of part K with the arc moves undone, each with room;
  3. backcalc3.py: the way from the end of the last tidying of part K-1 to the first of these pictures;
  4. part K-1 is made again with this way (BACK), part K with the arcs laid as in these pictures and no tidying between them.
If a step fails, part K is made in the usual way (tidying after every arc move).  The settings of every part are kept in
W/chain.json, so the run can be continued."""
import sys, os, subprocess, re, json, pickle, shutil, time
W = sys.argv[1]; FIRST = int(sys.argv[2]) if len(sys.argv) > 2 else 3
os.chdir('/home/claude/w16'); C = '/tmp/tight/chain3'; os.makedirs(C, exist_ok=True); PROV = W + '_prov'
BASE = dict(TIDY='local', WMIN='0.0', LOC0='4', LOC1='9', REP='2.7', FILL='0', TDUMP='1')
UENV = dict(ULAM='0.25', USTEPS='16', USWEEPS='40', UDSS='1.5', UDCC='2.2', UREP='2.2')
TOOL = {a: b for a, b in BASE.items() if a != 'TDUMP'}             # the arcs are undone with the settings of the generator
VAR = [{}, {'LIGHTMAX': '3.5'}, {'LIGHTMAX': '2.5'}, {'LR1': '5.5'}, {'LOCMAX': '9'}, {'ROUND': '12'}, {'RXX': '2.4'}]
R = [0, 0, 4, 2, 3, 1, 3, 2, 4, 4, 2, 2, 0, 3, 3, 1]                 # arc moves before the 4-moves 1..16
TREAT = {k for k in range(3, 11) if R[k - 1] >= 1}             # (also one arc move: every arc is laid as in the reference run, so the outer face stays the same)
REF = 'wr_raw'                                                      # the reference run: all parts with tidyings, pictures dumped
bad = re.compile(r'SWING|: new layout|spread the diagram|refused|Traceback|NOT the expected')
JS = f'{W}/chain.json'; S = json.load(open(JS)) if os.path.exists(JS) else dict(envs={}, mode={}, note={})
def save(): json.dump(S, open(JS, 'w'), indent=1)
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); open(f'{C}/driver.log', 'a').write(time.strftime('%H:%M:%S ') + s + '\n')
def clean(env): return {k: v for k, v in os.environ.items() if k not in ('BACK', 'PRES', 'NOTIDY', 'SETTLE', 'GLOBADJ', 'STOP', 'REVG', 'BCMODE')} | env
def anim(d, k, extra, tag):
    for f in (f'{d}/state_{k:02d}.pkl', f'{d}/part_{k:02d}.pkl', f'{d}/factor_{k + 1:02d}.txt', f'{d}/tdump_{k:02d}.pkl'):
        if os.path.exists(f): os.remove(f)
    t0 = time.time(); r = subprocess.run(['python3', '/tmp/tight/anim_local.py', d, str(k)], env=clean({**BASE, **extra}), capture_output=True, text=True)
    out = r.stdout + r.stderr; open(f'{C}/{tag}_{k:02d}.log', 'w').write(out); why = sorted(set(bad.findall(out)))
    ok = r.returncode == 0 and not why and os.path.exists(f'{d}/state_{k:02d}.pkl')
    say(f'   part {k} in {d} ({tag}) with {extra}: {"ok" if ok else why or r.returncode}, {time.time() - t0:.0f} s')
    return ok, out
def tool(args, env, log):
    r = subprocess.run(['python3'] + args, env=clean(env), capture_output=True, text=True); open(log, 'w').write(r.stdout + r.stderr)
    if r.returncode: say('   failed:', ' '.join(args[:1]), (r.stdout + r.stderr).strip().split('\n')[-1][:200])
    return r.returncode == 0
def plain(k, v):
    """part k in the usual way (tidying after every arc move)"""
    ok, out = anim(W, k, dict(v), 'plain')
    if ok: S['envs'][str(k)] = dict(v); S['mode'][str(k)] = 'plain'; save()
    return ok
def treated(k, v):
    mode = 'glob' if k == 3 else 'std'; kk = f'{k:02d}'; rev, uni, plan = f'{C}/rev_{kk}.pkl', f'{C}/uni_{kk}.pkl', f'{C}/plan_{kk}.pkl'
    if mode == 'std' and plan in S['envs'].get(str(k - 1), {}).get('BACK', '').split(':'):      # part k-1 ends with an earlier adjustment for this part: first without it
        e0 = dict(S['envs'][str(k - 1)]); b0 = [f for f in e0.pop('BACK').split(':') if f != plan]
        if b0: e0['BACK'] = ':'.join(b0)
        ok, out = anim(W, k - 1, e0, 'final'); S['envs'][str(k - 1)] = e0; save()
        if not ok: return 'part %d could not be made again without the adjustment' % (k - 1)
    td = pickle.load(open(f'{REF}/tdump_{kk}.pkl', 'rb')); g4 = [t for t in td if t['kind'] == 'pre4'][-1]['g']
    if not os.path.exists(uni):                                   # (the pictures of the first run are kept; here their corners are rounded)
        shutil.copy(f'/tmp/tight/chain/uni_{kk}.pkl', f'{C}/uniraw_{kk}.pkl')
        if not tool(['/tmp/tight/switch_ends.py', f'{C}/uniraw_{kk}.pkl', uni], dict(TOOL, **({'SWFREEZE': '1'} if mode == 'glob' else {})), f'{C}/round_{kk}.log'): return 'the ends could not be laid again'
        for l in open(f'{C}/round_{kk}.log').read().split('\n'):
            if l.startswith('arc') or l.startswith('laid'): say('      ' + l.strip()[:170])
    if not tool(['/tmp/tight/backcalc3.py', W, str(k), uni, plan], dict(BCMODE=mode), f'{C}/plan_{kk}.log'): return 'no plan'
    if mode == 'glob':
        env = dict(v, NOTIDY='1', GLOBADJ=plan, PRES=uni)
    else:
        e0 = dict(S['envs'].get(str(k - 1), {})); b0 = [f for f in e0.get('BACK', '').split(':') if f and f != plan]; e0.pop('BACK', None)
        if b0: e0['BACK'] = ':'.join(b0)
        e1 = dict(e0); e1['BACK'] = ':'.join(b0 + [plan])
        ok, out = anim(W, k - 1, e1, 'final')
        hit = [l for l in out.split('\n') if 'adjustment in advance: ' in l and ('small straight steps' in l or 'straight motion together' in l or 'straight pieces' in l) and 'no way' not in l and 'tried' not in l]
        if not ok or len(hit) < len(e1['BACK'].split(':')) - (1 if False else 0):
            say('   the adjustment was not made in part', k - 1, '(', len(hit), 'of', len(e1['BACK'].split(':')), '); part', k - 1, 'again without it'); anim(W, k - 1, e0, 'final'); return 'the adjustment in part %d failed' % (k - 1)
        S['envs'][str(k - 1)] = e1; save(); say('   ' + hit[-1].strip()[:200])
        env = dict(v, NOTIDY='1', SETTLE='0', PRES=uni)
    ok, out = anim(W, k, env, 'final'); n = len(re.findall(r'prescribed arc \d+: lifted', out)); need = R[k - 1] - (1 if mode == 'glob' else 0)
    if mode == 'glob' and 'goes straight to the picture' not in out and 'adjustment in advance: ' not in out: ok = False
    if not ok or n < need:
        if mode != 'glob': S['envs'][str(k - 1)] = e0; save(); anim(W, k - 1, e0, 'final')
        return 'part %d failed with the prescribed arcs (%d of %d laid as prescribed)' % (k, n, need)
    S['envs'][str(k)] = env; S['mode'][str(k)] = mode; save()
    for l in out.split('\n'):
        if re.search(r'prescribed arc|local tidying:|adjustment in advance|slack: length|reference run', l): say('      ' + l.strip()[:170])
    return None
vi = {FIRST: int(sys.argv[3])} if len(sys.argv) > 3 else {}; k = FIRST; runs = 0
while k <= 17:
    say(f'=== part {k}' + (f' ({R[k - 1]} arc moves)' if k <= 16 else '')); done = False
    for i in range(vi.get(k, 0), len(VAR)):
        v = VAR[i]; runs += 1
        if k in TREAT:
            why = treated(k, v)
            if why is None: done = True
            else: say('   not treated:', why); S['note'][str(k)] = why; S['envs'].pop(str(k), None); done = plain(k, v)
        else: S['envs'].pop(str(k), None); done = plain(k, v)
        if done: vi[k] = i + 1; break
    if done: k += 1; continue
    vi[k] = 0; k -= 1
    if k < 3 or runs > 60: say('stopped at part', k + 1, 'after', runs, 'tries'); save(); sys.exit(1)
    say('back to part', k, 'with its next setting')
save(); say('done')
