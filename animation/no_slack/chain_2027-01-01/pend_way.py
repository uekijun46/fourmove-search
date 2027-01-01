"""pend_way.py DUMP OUT: a way from the picture after the last arc to the tidy picture in which the strands keep their room; tries several settings"""
import sys, pickle, numpy as np, os, time
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
import guided as GD, straight as W
from anim_tight import quality, SP
s0, tgt, c0, g = pickle.load(open(sys.argv[1], 'rb'))
def rooms(st): return [quality(o[0], o[1], SP)['dss'] for o in st]
quiet = lambda *a: None
best = None
for name, kw in [('plain', dict()), ('dmin 0.8', dict(dmin=0.8)), ('dmin 1.0', dict(dmin=1.0, dsteps=12)), ('dmin 1.0 esc', dict(dmin=1.0, dsteps=12, escapes=3)),
                 ('dmin 1.2 N36', dict(dmin=1.2, dsteps=12, N=36)), ('N48 dmin 1.0', dict(dmin=1.0, dsteps=16, N=48)), ('sig6 dmin 1.0', dict(dmin=1.0, dsteps=12, sig=6.0))]:
    t0 = time.time(); kw = dict(kw); N = kw.pop('N', 24); sig = kw.pop('sig', 3.0)
    gd = GD.guided(s0, tgt, c0, N=N, sig=sig, say=quiet, tidy=(0.44, 0.06, 0, 2.7, 0.5), amin=40.0, **kw)
    if gd is None: print('%-16s no way (%.0f s)' % (name, time.time() - t0), flush=True); continue
    r = rooms(gd[0]); print('%-16s %d states, room min %.2f: %s (%.0f s)' % (name, len(gd[0]), min(r), ' '.join('%.2f' % x for x in r), time.time() - t0), flush=True)
    if best is None or min(r) > best[0]: best = (min(r), name, gd)
print('best:', best[1], '%.2f' % best[0]); pickle.dump(list(best[2][0]), open(sys.argv[2], 'wb'))
