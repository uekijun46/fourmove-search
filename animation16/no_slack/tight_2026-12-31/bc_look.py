import sys, pickle, numpy as np
sys.path.insert(0,'/home/claude/w16'); sys.path.insert(0,'/tmp/tight')
from scipy.spatial import cKDTree
R=pickle.load(open('wm_raw/part_10.pkl','rb'))
kind=lambda r: r['meta'][3][0][0] if r['meta'] and r['meta'][3] else ''
print(sorted(R[0].keys()))
for k in ('c','glow','tint','focus','fw','tint_a','glow_a','face','marks','c','s'):
    v=R[0].get(k); print(k, type(v).__name__, getattr(v,'shape',None) if hasattr(v,'shape') else (v if not hasattr(v,'__len__') or len(v)<6 else len(v)))
segs=[(0,82),(116,198),(240,322),(420,502)]
for a,b in segs:
    N=[len(R[t]['P']) for t in range(a,b)]; M1=int(np.unpackbits(R[a]['hl'])[:len(R[a]['P'])].sum())
    P0=R[a]['P'].astype(float); mv=[np.abs(R[t]['P'].astype(float)[M1:]-P0[M1:]).max() for t in range(a,b)]
    am=[np.abs(R[t]['P'].astype(float)[:M1]-P0[:M1]).max() for t in range(a,b)]
    print('scene',a,b,'N',set(N),'arc points',M1,'rest moves',max(mv),'arc moves: frames 0-31',max(am[:32]),'frame 32',am[32],'61',am[61],'62..',min(am[62:]),max(am[62:]), 'tint',[None if R[t].get('tint') is None else len(R[t]['tint']) for t in (a,a+21,a+40,b-1)], 'hl contiguous from 0', bool(np.unpackbits(R[a]['hl'])[:M1].all()), 'c,s',R[a]['c'],R[a]['s'],R[b-1]['c'],R[b-1]['s'])
# tidy end against the next scene start
for (ta,tb),(a,b) in zip([(82,116),(198,240),(322,420),(502,589)],[(116,198),(240,322),(420,502),(589,769)]):
    A=R[tb-1]['P'].astype(float); B=R[a]['P'].astype(float)
    d=B.mean(0)-A.mean(0)
    # robust shift: median of nearest-point offsets iterated
    sh=np.zeros(2)
    for it in range(20):
        dd,ii=cKDTree(B).query(A+sh); m=dd<=np.percentile(dd,70); sh=sh+np.median(B[ii[m]]-(A+sh)[m],axis=0)
    d1,_=cKDTree(B).query(A+sh); d2,_=cKDTree(A+sh).query(B)
    print('tidy end',tb-1,'-> scene',a,'points',len(A),len(B),'shift',np.round(sh,4),'A to B max %.4f, 99%% %.4f; B to A max %.4f, 99%% %.4f'%(d1.max(),np.percentile(d1,99),d2.max(),np.percentile(d2,99)), 'c,s',R[tb-1]['c'],R[tb-1]['s'],R[a]['c'],R[a]['s'], 'z same len', len(R[tb-1]['z']),len(R[a]['z']))
print(open('wm_raw/factor_10.txt').read(), open('wm_raw/factor_11.txt').read() if __import__('os').path.exists('wm_raw/factor_11.txt') else '')
