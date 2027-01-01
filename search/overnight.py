#!/usr/bin/env python3
"""Overnight search for 4-move trivializations of the unsolved knots.  Resumable: everything is kept in work/ and solved/.

    python3 overnight.py selftest                  # compiles, solves the cable of 4_1 (about a minute), checks the certificate
    python3 overnight.py run --hours 9 [--workers N] [--mem GB] [--deep 1] [--only T4_13,c5_2_p] [--weights T4_13=6,...]
    python3 overnight.py status                    # table of the best crossing numbers and of the last runs
    python3 overnight.py check                     # certificates of the best partial results (best/<target>.cert), checked by rcheck.py
    python3 overnight.py stop                      # the workers finish at once; "run" continues later

Each run of src/night.cpp starts from the start diagram or from one of the best diagrams found so far (work/<target>/pool)
with random parameters, and either solves the target (a diagram with at most 14 crossings) or gives new diagrams to the pool.
A target counts as solved only when solved/<target>.cert has been checked by src/rcheck.py."""
import argparse, glob, json, math, os, platform, random, shutil, subprocess, sys, time

ROOT = os.path.dirname(os.path.abspath(__file__)); os.chdir(ROOT)
W = {'T4_13': 5, 'c5_2_p': 4, 'c5_2_m': 2, 'T5_8': 3, 'T5_9': 2, 'T6_7': 1, 'c6_1_p': 1.5, 'c6_1_m': 1.5, 'c6_2_p': 1.5, 'c6_2_m': 1.5,
     'c6_3_p': 1, 'c6_3_m': 1, 'c7_2_p': .7, 'c7_2_m': .7, 'c7_3_p': .7, 'c7_3_m': .7}
MXN = 44                                                         # must be at least (crossings of an expanded diagram) + 4


def weight(t):
    return W.get(t, 0.35 if t.startswith('c7') else 0.12)


def targets():
    return sorted(os.path.basename(f)[:-4] for f in glob.glob('start/*.txt'))


def solved(t):
    return os.path.exists(f'solved/{t}.ok')


def build():
    os.makedirs('bin', exist_ok=True); cxx = os.environ.get('CXX') or shutil.which('g++') or shutil.which('clang++')
    if platform.system() == 'Darwin':
        cxx = os.environ.get('CXX') or 'clang++'
    for name in ('night', 'expand'):
        out, src = f'bin/{name}', f'src/{name}.cpp'
        if os.path.exists(out) and os.path.getmtime(out) > max(os.path.getmtime(f) for f in glob.glob('src/*.[ch]pp')):
            continue
        for opt in (['-march=native'], ['-mcpu=native'], []):
            r = subprocess.run([cxx, '-std=c++17', '-O3', *opt, f'-DMXN={MXN}', '-Ishim', '-o', out + '.tmp', src], capture_output=True, text=True)
            if r.returncode == 0:
                os.replace(out + '.tmp', out); break
        else:
            sys.exit(r.stderr[-3000:])


def ram_gb():
    try:
        return int(subprocess.check_output(['sysctl', '-n', 'hw.memsize'], stderr=subprocess.DEVNULL)) / 1e9
    except Exception:
        return os.sysconf('SC_PAGE_SIZE') * os.sysconf('SC_PHYS_PAGES') / 1e9


# ---- the pool: work/<t>/pool/<id>.json = {n, cls, parent, seg (file with the path from the parent's last diagram), uses}
def pool(t):
    out = []
    for f in glob.glob(f'work/{t}/pool/*.json'):
        try:
            out.append(json.load(open(f)))
        except Exception:
            pass
    return out


def start_of(t):
    v = open(f'start/{t}.txt').read().split(); n = int(v[0]); return n, ' '.join(v[:4 * n + 1])


def chain(t, e):
    """the lines of the path from the start diagram to the pool element e (or to the end of the file e)"""
    segs = []; P = {q['id']: q for q in pool(t)}
    while e is not None:
        segs.append([l.rstrip('\n') for l in open(e['seg']) if l[0] != '#']); e = P[e['parent']] if e['parent'] else None
    segs.reverse(); L = segs[0]
    for s in segs[1:]:
        assert s[0].split()[5:] == L[-1].split()[5:], 'the segments do not fit together'; L = L + s[1:]
    return L


def add_pool(t, fn, parent, run):
    blocks, cur = [], None
    for l in open(fn):
        if l[0] == '#':
            _, n, mv, c = l.split(); cur = [int(n), c, []]; blocks.append(cur)
        else:
            cur[2].append(l)
    os.makedirs(f'work/{t}/pool', exist_ok=True); P = pool(t); have = {(p['n'], p['cls']) for p in P}; best = min([p['n'] for p in P] + [b[0] for b in blocks]); new = 0
    for i, (n, c, L) in enumerate(blocks):
        if n > best + 2 or (n, c) in have or sum(p['n'] == n for p in P) >= 60:
            continue
        have.add((n, c)); e = dict(id=f'{run}_{i}', n=n, cls=c, parent=parent, seg=f'work/{t}/pool/{run}_{i}.seg', uses=0, t=time.time())
        open(e['seg'], 'w').writelines(L); json.dump(e, open(f'work/{t}/pool/{run}_{i}.json', 'w')); P.append(e); new += 1
    os.remove(fn); return new


def certify(t, lines):
    """path -> certificate -> independent check"""
    os.makedirs('solved', exist_ok=True); b = f'solved/{t}'; open(b + '.path', 'w').write('\n'.join(lines) + '\n')
    r = subprocess.run(['bin/expand', b + '.path', f'start/{t}.txt'], stdout=open(b + '.cert', 'w'), stderr=subprocess.PIPE, text=True)
    q = subprocess.run([sys.executable, 'src/rcheck.py', b + '.cert'], capture_output=True, text=True); s = q.stdout + q.stderr + r.stderr
    n, a = start_of(t); first = open(b + '.cert').readline().split()
    ok = r.returncode == 0 and q.returncode == 0 and 'OK' in q.stdout.split() and 'NOT' not in q.stdout and first[0] == 'S' and ' '.join(first[1:]) == a \
        and int(lines[-1].split()[5]) <= 14
    log(f'{t}: checker says: {s.strip()[-300:]}')
    if ok:
        open(b + '.ok', 'w').write(s)
    else:
        for e in ('.path', '.cert'):
            os.replace(b + e, b + e + f'.rejected{int(time.time())}')
    return ok


def log(s):
    s = time.strftime('%m-%d %H:%M:%S ') + s; print(s, flush=True); os.makedirs('work', exist_ok=True); open('work/night.log', 'a').write(s + '\n')


def draw(rng, t, n0, best, deep):
    """random parameters of one run; n0: crossings of the first diagram"""
    c = rng.choice
    if deep:
        return dict(mink=c([0, 1, 1]), cap=min(n0 + c([4, 5, 6]), MXN - 4), rel=0, B=c([.5, 1, 1.5, 2]), R=c([0, 1]), sl=1, V=c([0, 0, .15]), pk=1)
    big = n0 > best + 6
    o = dict(mink=rng.choices([2, 1, 0], [.5, .35, .15])[0], rel=c([3, 4, 5, 6]), B=c([.5, 1, 1, 1.5, 2, 3]), R=c([0, .5, 1, 2, 3]), RC=c([0, 0, 1, 2, 4]),
             V=c([0, 0, .15, .3]), L=c([0, 0, 0, .3, .7]), sl=c([1, 1, 1, 0, 2]), quota=c([0, 0, 0, 30, 100, 400]), pk=c([1, 1, 2]))
    o['cap'] = min(n0 + (c([1, 2, 3]) if big else c([2, 3, 4, 5, 6])), MXN - 4)
    if o['mink'] == 2:
        o['k1'] = c([-99, 0, 1, 2]); o['k0'] = c([-99, -99, 0])
    if o['mink'] == 0:
        o['cap'] = max(n0, min(o['cap'], n0 + 4)); o['B'] = max(o['B'], 1)
    return o


def launch(t, a, rng, deep, tend, busy):
    P = pool(t); n0, _ = start_of(t); best = min([p['n'] for p in P] + [n0]); e = None
    if P and (deep or rng.random() > (0.3 if best > 14 else 1)):
        Q = [p for p in P if p['n'] == best] if deep else P
        e = rng.choices(Q, [3.0 ** (best - p['n']) / (1 + p['uses']) for p in Q])[0]; e['uses'] += 1
        json.dump(e, open(f"work/{t}/pool/{e['id']}.json", 'w')); n0 = e['n']
    run = time.strftime('%m%d%H%M%S') + '%03d' % rng.randrange(1000); d = f'work/{t}'; os.makedirs(d, exist_ok=True)
    st = f'start/{t}.txt'
    if e:
        st = f'{d}/{run}.start'; L = [l for l in open(e['seg']) if l[0] != '#']; open(st, 'w').write(' '.join(L[-1].split()[5:]) + '\n')
    o = draw(rng, t, n0, best, deep); left = max(60, tend - time.time())
    o.update(time=int(left if deep else min(left, rng.choice([240, 600, 1200, 2400]))), mem=round(a.deepmem if deep else a.mem, 2), seed=rng.randrange(10 ** 6), log=600, goal=14)
    p = subprocess.Popen(['nice', '-n', '10', 'bin/night', st, f'{d}/{run}'] + [f'{k}={v}' for k, v in o.items()], stdout=open(f'{d}/{run}.log', 'w'), stderr=subprocess.STDOUT)
    return dict(p=p, t=t, e=e, run=run, o=o, deep=deep, t0=time.time(), n0=n0)


def finish(j, stopped=False):
    t, run = j['t'], j['run']; d = f'work/{t}/{run}'; txt = open(d + '.log').read().strip().split('\n'); last = next((l for l in reversed(txt) if ' best ' in l and 'states' in l), txt[-1])
    par = j['e']['id'] if j['e'] else None; new = 0; res = last.split()[0] if last else '?'
    if os.path.exists(d + '.path') and not solved(t):
        tail = [l.rstrip('\n') for l in open(d + '.path')]; L = (chain(t, j['e']) + tail[1:]) if j['e'] else tail
        assert not j['e'] or tail[0].split()[5:] == chain(t, j['e'])[-1].split()[5:]
        ok = certify(t, L); log(f'*** {t} ' + ('SOLVED: certificate checked, solved/%s.cert' % t if ok else 'claimed solved, but the check FAILED'))
    elif os.path.exists(d + '.pool'):
        new = add_pool(t, d + '.pool', par, run)
    elif j['p'].returncode not in (0, 1) and not stopped:
        log(f'{t} {run}: exit code {j["p"].returncode}: {txt[-1][-200:]}')
    b = min([p['n'] for p in pool(t)] + [start_of(t)[0]])
    with open('work/runs.tsv', 'a') as f:
        f.write('\t'.join(map(str, [time.strftime('%m-%d %H:%M'), t, j['n0'], 'deep' if j['deep'] else '-', int(time.time() - j['t0']), res, b, new, last[:160], json.dumps(j['o'])])) + '\n')
    for x in ('.start', '.path'):
        if os.path.exists(d + x):
            os.remove(d + x)


def bests():
    f = 'work/best.json'; return json.load(open(f)) if os.path.exists(f) else {}


def run(a):
    build(); rng = random.Random(); tend = time.time() + 3600 * a.hours; cores = os.cpu_count(); ram = ram_gb()
    if os.path.exists('work/STOP'):
        os.remove('work/STOP')
    a.workers = a.workers or max(1, cores - 2); a.deep = min(a.deep, max(0, a.workers - 1)); tot = 0.65 * ram
    a.deepmem = 0.4 * tot / a.deep if a.deep else 0; a.mem = a.mem or min(6, (tot - a.deep * a.deepmem) / max(1, a.workers - a.deep))
    if a.weights:
        W.update({k: float(v) for k, v in (x.split('=') for x in a.weights.split(','))})
    T = a.only.split(',') if a.only else targets(); jobs = []; B = bests()
    log(f'start: {a.hours} h, {a.workers} workers ({a.deep} deep), {a.mem:.1f} GB each ({a.deepmem:.1f} deep), {cores} cores, {ram:.0f} GB')
    try:
        while True:
            for j in [j for j in jobs if j['p'].poll() is not None]:
                jobs.remove(j); finish(j); t = j['t']; b = min([p['n'] for p in pool(t)] + [start_of(t)[0]])
                if b < B.get(t, [99])[0]:
                    B[t] = [b, time.time()]; log(f'{t}: new best {b}'); json.dump(B, open('work/best.json', 'w'))
            for j in jobs:
                if solved(j['t']):
                    j['p'].terminate()
            if os.path.exists('work/STOP') or time.time() > tend - 30:
                break
            open_ = [t for t in T if not solved(t)]
            if not open_:
                break
            while len(jobs) < a.workers:
                deep = sum(j['deep'] for j in jobs) < a.deep
                w = [weight(t) * (3 if t in B and time.time() - B[t][1] < 3600 else 1) / (1 + 2 * sum(j['t'] == t for j in jobs)) for t in open_]
                c = [t for t in ('T4_13', 'c5_2_p', 'T5_8') if t in open_ and pool(t)]
                t = rng.choices(c, [weight(t) for t in c])[0] if deep and c else rng.choices(open_, w)[0]
                jobs.append(launch(t, a, rng, bool(deep and c), tend, jobs))
                if deep and not c:                              # no diagram for the deep search yet: an ordinary run
                    break
            time.sleep(3)
    except KeyboardInterrupt:
        pass
    for j in jobs:
        j['p'].terminate()
    for j in jobs:
        j['p'].wait(); finish(j, True)
    log('stopped'); status()


def status(*_):
    R = [l.rstrip('\n').split('\t') for l in open('work/runs.tsv')] if os.path.exists('work/runs.tsv') else []
    print(f'{"target":8} {"start":>5} {"best":>5} {"pool":>5} {"runs":>5} {"hours":>6}  solved')
    for t in targets():
        P = pool(t); r = [x for x in R if x[1] == t]; h = sum(int(x[4]) for x in r) / 3600; n = start_of(t)[0]
        print(f'{t:8} {n:5} {min([p["n"] for p in P] + [n]):5} {len(P):5} {len(r):5} {h:6.1f}  {"YES (certificate checked)" if solved(t) else ""}')
    if os.path.exists('work/night.log'):
        print(''.join(open('work/night.log').readlines()[-8:]))


def check(a):
    """certificates of the best partial results: best/<t>.cert goes from the start diagram to the best diagram found"""
    build(); os.makedirs('best', exist_ok=True)
    for t in (a.only.split(',') if a.only else targets()):
        P = pool(t)
        if not P:
            continue
        e = min(P, key=lambda p: (p['n'], p['t'])); open(f'best/{t}.path', 'w').write('\n'.join(chain(t, e)) + '\n')
        c = subprocess.run(['bin/expand', f'best/{t}.path', f'start/{t}.txt'], capture_output=True, text=True); open(f'best/{t}.cert', 'w').write(c.stdout)
        q = subprocess.run([sys.executable, 'src/rcheck.py', f'best/{t}.cert'], capture_output=True, text=True); print(t, (q.stdout + c.stderr + q.stderr[-300:]).strip(), flush=True)


def selftest(a):
    build(); os.makedirs('selftest', exist_ok=True); st = 'selftest/c4_1.txt'
    r = subprocess.run(['bin/night', st, 'selftest/c4_1', 'cap=18', 'mink=2', 'B=1.5', 'V=.2', 'time=600', 'mem=1', 'goal=14'], capture_output=True, text=True); print(r.stdout[-400:])
    c = subprocess.run(['bin/expand', 'selftest/c4_1.path', st], capture_output=True, text=True); open('selftest/c4_1.cert', 'w').write(c.stdout)
    q = subprocess.run([sys.executable, 'src/rcheck.py', 'selftest/c4_1.cert'], capture_output=True, text=True); print(q.stdout, q.stderr, c.stderr)
    sys.exit(0 if 'OK' in q.stdout.split() else 1)


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); p.add_argument('cmd', choices=['run', 'status', 'stop', 'check', 'selftest'])
    p.add_argument('--hours', type=float, default=9); p.add_argument('--workers', type=int, default=0); p.add_argument('--mem', type=float, default=0)
    p.add_argument('--deep', type=int, default=1); p.add_argument('--only', default=''); p.add_argument('--weights', default=''); a = p.parse_args()
    if a.cmd == 'stop':
        os.makedirs('work', exist_ok=True); open('work/STOP', 'w').close()
    else:
        dict(run=run, status=status, check=check, selftest=selftest)[a.cmd](a)
