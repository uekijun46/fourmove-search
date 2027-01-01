"""full_retry.py WORK [FIRST] [LOWEST]: the parts FIRST..17 one after the other (the parts before must be there).  If a part needs a
move that is not in the sequence (SWING: an arc is taken around the whole diagram because the bigon of the 4-move is the outer face),
or a new layout, the part is made again with slightly different settings; if no setting helps, the part before it is made again with
its next setting (not below the part LOWEST).  The settings taken are written to WORK/variants.txt."""
import sys, os, subprocess, re
W = sys.argv[1]; first = int(sys.argv[2]) if len(sys.argv) > 2 else 1; lowest = int(sys.argv[3]) if len(sys.argv) > 3 else first
BASE = dict(TIDY='local', WMIN='0.0', LOC0='4', LOC1='9', REP='2.7', FILL=os.environ.get('FILL', '0'))
VAR = [{}, {'LIGHTMAX': '3.5'}, {'LIGHTMAX': '2.5'}, {'LR1': '5.5'}, {'LOCMAX': '9'}, {'ROUND': '12'}, {'RXX': '2.4'}]
bad = re.compile(r'SWING|: new layout|spread the diagram|refused|Traceback')
os.chdir('/home/claude/w16'); nxt = {}; taken = {}; k = first; runs = 0
def clear(k):
    for f in (f'{W}/state_{k:02d}.pkl', f'{W}/part_{k:02d}.pkl', f'{W}/factor_{k + 1:02d}.txt'):
        if os.path.exists(f): os.remove(f)
while k <= 17:
    done = False
    for i in range(nxt.get(k, 0), len(VAR)):
        v = VAR[i]; clear(k); runs += 1
        r = subprocess.run(['python3', '/tmp/tight/anim_local.py', W, str(k)], env={**os.environ, **BASE, **v}, capture_output=True, text=True)
        out = r.stdout + r.stderr; why = sorted(set(bad.findall(out)))
        open(f'/tmp/tight/{W}.log', 'a').write(f'=== part {k} with {v}\n' + out)
        if r.returncode == 0 and not why and os.path.exists(f'{W}/state_{k:02d}.pkl'):
            print('part', k, 'ok with', v, flush=True); nxt[k] = i + 1; taken[k] = v; done = True; break
        print('part', k, 'with', v, '->', why or r.returncode, flush=True)
        if 'SWING' in why and not re.search(r'PU-(over|under) done', out.split('SWING')[0][-4000:] if False else out) :
            break
    if done:
        k += 1; continue
    nxt[k] = 0; clear(k); k -= 1
    if k < lowest or runs > 70:
        print('stopped at part', k + 1, 'after', runs, 'runs', flush=True); sys.exit(1)
    print('back to part', k, flush=True)
open(f'{W}/variants.txt', 'w').write(''.join(f'{k} {v}\n' for k, v in sorted(taken.items()))); print('done after', runs, 'runs', flush=True)
