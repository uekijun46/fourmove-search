"""Continue the 4-move search for a torus knot from a frontier diagram of an earlier torus_search.py run.

usage: python3 frontier_search.py JOB [JOB ...] [--budget 3600] [--width 24] [--extra 12] [--noise 2.5]
                                  [--workers W] [--pass NAME] [--tries 200] [--out results/torus]

JOB is P_Q:SRC:I:SEED, e.g. 4_13:t3:0:5000: start from entry I of <out>/progress/T_P_Q_SRC_frontier.pkl (written
by torus_search.py --progress, or by this script) and run table_search.search from that diagram (polish_start=False, witness=True,
known=known13, kmax=13, kpol=20) with the given seed.

The frontier entry carries the chain of 4-moves from the polished closed braid to the frontier diagram and the seed of
every polishing simplification.  For a file written by torus_search.py the seed of the first polishing is the first
draw of random.Random(seed of the earlier run), which is read from the header of <out>/progress/T_P_Q_SRC.log; a file
written by this script is a dict {'s0': seed of the first polishing, 'entries': [...]}.  The script replays the whole earlier
chain before it starts, and if the new search succeeds, it joins the two chains into one fourmove-cert/2 certificate
from the closed braid, writes <out>/T_P_Q.json after check() passes, and appends a line to
<out>/frontier_log.tsv (job, pass, status, end, moves, frontier crossings, depth, seen, seconds, fewest crossings
reached, settings).  An unsolved job writes its own 5 smallest diagrams, with the chains joined to the closed braid, to
<out>/progress/T_P_Q_PASS-SEED_frontier.pkl, so that the next job can be P_Q:PASS-SEED:I:SEED2.  Jobs already in frontier_log.tsv for this pass are skipped, so a run is resumed by repeating the command.
Per-depth progress goes to <out>/progress/<job>_<pass>.log.
"""
import argparse, os, pickle, random, re, time, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
import spherogram
from fm import link_to_diag, insert_twist
from certlib import FORMAT, enc, pd_of, check, save, canonical_code, _simplified
from table_search import search
from cable_search import known13
from torus_search import word


def same(A, B):
    return A[0] == B[0] and canonical_code(*A) == canonical_code(*B)


def load_job(out, job):
    pq, opass, i, seed = job.split(':')
    p, q = map(int, pq.split('_'))
    base = os.path.join(out, 'progress', f'T_{p}_{q}_{opass}')
    fr = pickle.load(open(base + '_frontier.pkl', 'rb'))
    if isinstance(fr, dict):
        return p, q, fr['entries'][int(i)], ('s0', fr['s0']), int(seed)
    head = open(base + '.log').readline()
    oseed = int(re.search(r'seed (\d+)', head).group(1))
    return p, q, fr[int(i)], oseed, int(seed)


def replay(p, q, entry, oseed):
    """Check the stored chain from the closed braid to the frontier diagram; return the start witness."""
    k, F, chain, seeds = entry
    D = link_to_diag(spherogram.Link(braid_closure=word(p, q)))
    s0 = oseed[1] if isinstance(oseed, tuple) else random.Random(oseed).randrange(10 ** 9)
    assert same(_simplified(D, 'global', s0), chain[0][0]), 'start polishing does not replay'
    for j, ((A, mv), sd) in enumerate(zip(chain, seeds)):
        nxt = chain[j + 1][0] if j + 1 < len(chain) else F
        raw = insert_twist(A[0], A[1], mv[0], mv[1], mv[2], 4)
        assert same(_simplified(raw, 'global', sd), nxt), f'step {j + 1} does not replay'
    return dict(dir='forward', mode='global', seed=s0)


def work(args):
    job, opts = args
    t0 = time.time()
    p, q, entry, oseed, seed = load_job(opts['out'], job)
    k, F, fchain, fseeds = entry
    R0 = replay(p, q, entry, oseed)
    logf = open(os.path.join(opts['out'], 'progress', f"{job.replace(':', '_')}_{opts['passname']}.log"), 'a')
    logf.write(f"# {job} pass {opts['passname']}: T({p},{q}) from a {k}-crossing frontier diagram after "
               f"{len(fchain)} moves; width {opts['width']} extra {opts['extra']} noise {opts['noise']} "
               f"budget {opts['budget']}\n")
    logf.flush()

    def plog(msg):
        logf.write(msg + '\n')
        logf.flush()
    chain, end, st = search(F, opts['width'], 100000, opts['budget'], opts['extra'], seed, known=known13, kmax=13,
                            kpol=20, level=False, witness=True, polish_start=False, noise=opts['noise'],
                            log=plog, frontier=5)
    st['sec'] = time.time() - t0
    fr = st.pop('frontier', None)
    st['fewest'] = min(k, fr[0][0]) if fr else k
    st['k'] = k
    if chain is None and fr:
        joined = [(c, Dg, fchain + ch, list(fseeds) + list(sd)) for c, Dg, ch, sd in fr]
        with open(os.path.join(opts['out'], 'progress', f"T_{p}_{q}_{opts['passname']}-{seed}_frontier.pkl"),
                  'wb') as f:
            pickle.dump(dict(s0=R0['seed'], entries=joined), f)
        plog(f"# frontier {[(c, len(ch)) for c, _, ch, _ in joined]} saved as {opts['passname']}-{seed}")
    if chain is None:
        plog(f"# end: unsolved, fewest crossings reached {st['fewest']}")
        logf.close()
        return dict(job=job, p=p, q=q, status='unsolved', **st)
    full = fchain + chain
    R = [R0] + [dict(dir='forward', mode='global', seed=s) for s in fseeds] + st.pop('R')[1:]
    steps = [{'D': enc(*Dg), 'PD': pd_of(*Dg), 'move': [list(mv[0]), list(mv[1]), mv[2]]} for Dg, mv in full]
    cert = dict(format=FORMAT, components=1, start={'braid': word(p, q)},
                end='unknot' if end == 'unknot' else {'known': end},
                description=f'torus knot T({p},{q}) to {end}', steps=steps)
    cert['start_R'] = R[0]
    for stp, w in zip(steps, R[1:]):
        if w is not None:
            stp['R'] = w
    msgs = []
    ok, methods = check(cert, log=msgs.append, tries=opts['tries'], record=True)
    plog(f"# end: {'solved' if ok else 'check_failed'} {end} after {len(full)} moves")
    logf.close()
    weak = [s for s, h in methods if not h.startswith(('Reidemeister', 'Regina'))]
    return dict(job=job, p=p, q=q, status='solved' if ok else 'check_failed', end=end, moves=len(full), weak=weak,
                cert=cert, msgs=msgs if not ok else [], **st)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('jobs', nargs='+')
    ap.add_argument('--budget', type=float, default=3600)
    ap.add_argument('--width', type=int, default=24)
    ap.add_argument('--extra', type=int, default=12)
    ap.add_argument('--noise', type=float, default=2.5)
    ap.add_argument('--workers', type=int, default=os.cpu_count())
    ap.add_argument('--tries', type=int, default=200)
    ap.add_argument('--pass', dest='passname', default='f1')
    ap.add_argument('--out', default='results/torus')
    a = ap.parse_args()
    logp = os.path.join(a.out, 'frontier_log.tsv')
    done, solved = set(), set()
    if os.path.exists(logp):
        for line in open(logp):
            f = line.rstrip('\n').split('\t')
            if f[1] == a.passname:
                done.add(f[0])
            if f[2] == 'solved':
                solved.add(f[0].split(':')[0])
    if os.path.exists(os.path.join(a.out, 'log.tsv')):
        for line in open(os.path.join(a.out, 'log.tsv')):
            f = line.rstrip('\n').split('\t')
            if len(f) > 3 and f[3] == 'solved':
                solved.add(f'{f[0]}_{f[1]}')
    todo = [j for j in a.jobs if j not in done and j.split(':')[0] not in solved]
    print(f'{len(todo)} jobs to do, pass {a.passname}: {todo}', flush=True)
    opts = dict(budget=a.budget, width=a.width, extra=a.extra, noise=a.noise, tries=a.tries, passname=a.passname,
                out=a.out)
    with Pool(min(a.workers, max(1, len(todo)))) as pool:
        for r in pool.imap_unordered(work, [(j, opts) for j in todo]):
            if r['status'] == 'solved':
                path = os.path.join(a.out, f"T_{r['p']}_{r['q']}.json")
                if os.path.exists(path):
                    path = path[:-5] + f"_{r['job'].replace(':', '_')}.json"
                save(r['cert'], path)
            with open(logp, 'a') as f:
                f.write('\t'.join(map(str, [r['job'], a.passname, r['status'], r.get('end', ''), r.get('moves', ''),
                                            r['k'], r['depth'], r['seen'], f"{r['sec']:.1f}", r['fewest'],
                                            f'width={a.width},extra={a.extra},noise={a.noise}'])) + '\n')
            print(f"{r['job']}: {r['status']} {r.get('end', '')} {r.get('moves', '')} moves, fewest {r['fewest']} "
                  f"({r['sec']:.0f}s)", flush=True)
            if r['status'] == 'check_failed':
                print('CHECK FAILED', r['msgs'][-3:], flush=True)


if __name__ == '__main__':
    main()
