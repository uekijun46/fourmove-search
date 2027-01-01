"""chain_bc5.py W [FIRST] (2027-01-01 evening: also the parts 11 to 16; their pictures come from fwd_uni.py): the whole animation with the adjustment in advance (parts FIRST..17; the parts before must be there).

For a part K with two or more arc moves:
  1. part K is made once with tidyings in a trial folder (from the state before it);
  2. reverse_arcs.py, union.py: the pictures of part K with the arc moves undone, each with room;
  3. backcalc3.py: the way from the end of the last tidying of part K-1 to the first of these pictures;
  4. part K-1 is made again with this way (BACK), part K with the arcs laid as in these pictures and no tidying between them.
If a step fails, part K is made in the usual way (tidying after every arc move).  The settings of every part are kept in
W/chain.json, so the run can be continued."""
import sys, os, subprocess, re, json, pickle, shutil, time
W = sys.argv[1]; FIRST = int(sys.argv[2]) if len(sys.argv) > 2 else 3
HERE = os.path.dirname(os.path.abspath(__file__)); C = os.environ.get('CDIR', 'chain'); FWDMIN = int(os.environ.get('FWDMIN', '11')); mode_of = lambda k: 'glob' if k == 3 else 'std'; os.makedirs(C, exist_ok=True); PROV = W + '_prov'
SPEED = dict(TPX='3.45', BACKN='150')                               # the speed of the motions of the whole curve (as in the run of 2027-01-01, 05 h)
BASE = dict(TIDY='local', WMIN='0.0', LOC0='4', LOC1='9', REP='2.7', FILL='0', TDUMP='1')
UENV = dict(ULAM='0.25', USTEPS='16', USWEEPS='40', UDSS='1.5', UDCC='2.2', UREP='2.2')
TOOL = {a: b for a, b in BASE.items() if a != 'TDUMP'}             # the arcs are undone with the settings of the generator
VAR = [{}, {'LIGHTMAX': '3.5'}, {'LIGHTMAX': '2.5'}, {'LR1': '5.5'}, {'LOCMAX': '9'}, {'ROUND': '12'}, {'RXX': '2.4'}]
R = [0, 0, 4, 2, 3, 1, 3, 2, 4, 4, 2, 2, 0, 3, 3, 1]                 # arc moves before the 4-moves 1..16
TREAT = {k for k in range(3, 17) if R[k - 1] >= 1}             # (also one arc move: every arc is laid as in the reference run, so the outer face stays the same)
REF = os.environ.get('REF', 'reference_run')                                                      # the reference run: all parts with tidyings, pictures dumped
bad = re.compile(r'SWING|: new layout|spread the diagram|refused|Traceback|NOT the expected')
JS = f'{W}/chain.json'; S = json.load(open(JS)) if os.path.exists(JS) else dict(envs={}, mode={}, note={})
def save(): json.dump(S, open(JS, 'w'), indent=1)
def say(*a):
    s = ' '.join(str(x) for x in a); print(s, flush=True); open(f'{C}/driver.log', 'a').write(time.strftime('%H:%M:%S ') + s + '\n')
def clean(env): return {k: v for k, v in os.environ.items() if k not in ('BACK', 'PRES', 'NOTIDY', 'SETTLE', 'GLOBADJ', 'STOP', 'REVG', 'BCMODE')} | env
def anim(d, k, extra, tag):
    for f in (f'{d}/state_{k:02d}.pkl', f'{d}/part_{k:02d}.pkl', f'{d}/factor_{k + 1:02d}.txt', f'{d}/tdump_{k:02d}.pkl'):
        if os.path.exists(f): os.remove(f)
    pw = {'PENDWAY': 'first_run/pendway_10.pkl'} if k == 10 and os.path.exists('first_run/pendway_10.pkl') else {}
    t0 = time.time(); r = subprocess.run(['python3', f'{HERE}/anim_local.py', d, str(k)], env=clean({**BASE, **SPEED, **pw, **extra}), capture_output=True, text=True)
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
def treated(k, v, start=None):
    mode = 'glob' if k == 3 else 'std'; kk = f'{k:02d}'; rev, uni, plan = f'{C}/rev_{kk}.pkl', f'{C}/uni_{kk}.pkl', f'{C}/plan_{kk}.pkl'
    if mode == 'std' and plan in S['envs'].get(str(k - 1), {}).get('BACK', '').split(':'):      # part k-1 ends with an earlier adjustment for this part: first without it
        e0 = dict(S['envs'][str(k - 1)]); b0 = [f for f in e0.pop('BACK').split(':') if f != plan]
        if b0: e0['BACK'] = ':'.join(b0)
        ok, out = anim(W, k - 1, e0, 'final'); S['envs'][str(k - 1)] = e0; save()
        if not ok: return 'part %d could not be made again without the adjustment' % (k - 1)
    if k >= FWDMIN and os.path.exists(uni): os.remove(uni)               # (they depend on the state of the run before this part)
    if not os.path.exists(uni):                                   # (the pictures of the first run are kept; here their corners are rounded)
        if k < FWDMIN: shutil.copy(f'first_run/uni_{kk}.pkl', f'{C}/uniraw_{kk}.pkl')
        else:                                                       # the pictures of a trial of this part without tidying (fwd_uni.py), then room for all pictures
            fwd = f'{C}/fwd_{kk}.pkl'
            if not tool([f'{HERE}/fwd_uni.py', W, str(k), fwd], {'START': start} if start else {}, f'{C}/fwd_{kk}.out'): return 'no trial without tidying'
            for l in open(f'{C}/fwd_{kk}.out').read().split('\n'):
                if l.startswith('try') or 'other side' in l or l.startswith('pictures') or l.startswith('the trial starts'): say('      ' + l.strip()[:170])
            if not tool([f'{HERE}/union.py', fwd, f'{C}/uniraw_{kk}.pkl'], dict(TOOL, **UENV), f'{C}/uni_{kk}.log'): return 'no room for all pictures'
            for l in open(f'{C}/uni_{kk}.log').read().split('\n'):
                if l.startswith('at the start') or l.startswith('at the end'): say('      ' + l.strip()[:200])
        fz = {'SWFREEZE': '1'} if mode == 'glob' else {}
        if not tool([f'{HERE}/switch_ends.py', f'{C}/uniraw_{kk}.pkl', f'{C}/unisw_{kk}.pkl'], dict(TOOL, **fz), f'{C}/round_{kk}.log'): return 'the ends could not be laid again'
        for l in open(f'{C}/round_{kk}.log').read().split('\n'):
            if l.startswith('arc') or l.startswith('laid'): say('      ' + l.strip()[:170])
        gm = dict(x.split(':') for x in os.environ.get('RPGMIN_K', '').split(',') if x).get(str(k))         # RPGMIN_K=15:0.7,...: for these parts an arc may end nearer to a crossing of the rest
        if not tool([f'{HERE}/round_pics.py', f'{C}/unisw_{kk}.pkl', uni], dict(TOOL, **({'RPGMIN': gm} if gm else {})), f'{C}/corners_{kk}.log'): return 'the corners could not be rounded'      # every corner of every picture (2027-01-01 night)
        for l in open(f'{C}/corners_{kk}.log').read().split('\n'):
            if l.startswith('corners over') or l.startswith('tidy picture: ') or 'stays' in l: say('      ' + l.strip()[:200])
    if not tool([f'{HERE}/backcalc3.py', W, str(k), uni, plan], dict(BCMODE=mode), f'{C}/plan_{kk}.log'): return 'no plan'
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
        env = dict(v, NOTIDY='1', SETTLE='0', PRES=uni, **({'PRESEND': '0'} if k >= FWDMIN else {}))      # (parts 11-16: the tidying before the 4-move is the usual one; the next part is planned from where the run arrives)
    ok, out = anim(W, k, env, 'final'); n = len(re.findall(r'prescribed arc \d+: lifted', out)); need = R[k - 1] - (1 if mode == 'glob' else 0)
    if mode == 'glob' and 'goes straight to the picture' not in out and 'adjustment in advance: ' not in out: ok = False
    if not ok or n < need:
        if mode != 'glob': S['envs'][str(k - 1)] = e0; save(); anim(W, k - 1, e0, 'final')
        return 'part %d failed with the prescribed arcs (%d of %d laid as prescribed)' % (k, n, need)
    S['envs'][str(k)] = env; S['mode'][str(k)] = mode; save()
    for l in out.split('\n'):
        if re.search(r'prescribed arc|local tidying:|adjustment in advance|slack: length|reference run', l): say('      ' + l.strip()[:170])
    return None
if os.environ.get('RESET'):                                         # the part before the first one is made again without an adjustment of an earlier run
    e0 = dict(S['envs'].get(str(FIRST - 1), {}))
    if e0.pop('BACK', None) is not None:
        ok, _ = anim(W, FIRST - 1, e0, 'reset'); assert ok, 'part %d could not be made again' % (FIRST - 1); S['envs'][str(FIRST - 1)] = e0; save()
vi = {FIRST: int(sys.argv[3])} if len(sys.argv) > 3 else {}; k = FIRST; runs = 0
while k <= 17:
    say(f'=== part {k}' + (f' ({R[k - 1]} arc moves)' if 1 <= k <= 16 else '')); done = False
    for i in range(vi.get(k, 0), len(VAR)):
        v = VAR[i]; runs += 1
        if k in TREAT:
            why = treated(k, v)
            fo = f'{C}/fwd_{k:02d}.out'
            if why == 'no trial without tidying' and os.path.exists(fo) and 'has not the outer face of the reference run' in open(fo).read() and str(k) not in S.setdefault('clasp', {}):
                # the 4-move before this part was made at another clasp than in the reference run (a diagram with a symmetry; the usual choice depends on lengths): the other clasp
                e_ = dict(S['envs'].get(str(k - 1), {})); e_.pop('CLASPALT', None) if 'CLASPALT' in e_ else e_.update(CLASPALT='1'); ok_, _ = anim(W, k - 1, e_, 'clasp')
                if ok_: S['envs'][str(k - 1)] = e_; S['clasp'][str(k)] = e_.get('CLASPALT', '0'); save(); say('   part', k - 1, 'again with the other clasp of its 4-move; part', k, 'again'); why = treated(k, v)
            if why is not None and k >= FWDMIN and mode_of(k) != 'glob' and os.path.exists(f'{C}/uniraw_{k:02d}.pkl'):      # once more: the trial starts from the picture with room of the first trial
                say('   not treated:', why, '-> a second trial, from the picture with room'); shutil.copy(f'{C}/uniraw_{k:02d}.pkl', f'{C}/uniraw_{k:02d}_pass1.pkl'); why = treated(k, v, f'{C}/uniraw_{k:02d}_pass1.pkl')
                if why is None: S['note'][str(k)] = 'second trial'
            if why is None: done = True
            else: say('   not treated:', why); S['note'][str(k)] = why; S['envs'].pop(str(k), None); done = plain(k, v)
        else: S['envs'].pop(str(k), None); done = plain(k, v)
        if done: vi[k] = i + 1; break
    if done: k += 1; continue
    vi[k] = 0; k -= 1
    if k < max(3, FIRST - 1) or runs > 60: say('stopped at part', k + 1, 'after', runs, 'tries'); save(); sys.exit(1)
    say('back to part', k, 'with its next setting')
save(); say('done')
