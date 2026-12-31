import sys, pickle, numpy as np, time
sys.path.insert(0, '/tmp/tight'); sys.path.insert(0, '/home/claude/w16')
import guided as GD, straight as W
from anim_tight import quality, SP
from scipy.spatial import cKDTree
s0, tgt, c0, g = pickle.load(open(sys.argv[1], 'rb'))
room = lambda o: quality(o[0], o[1], SP)['dss']
def dn(P,m=6):
    Q=np.vstack([P,P[:1]]); t=np.arange(len(P)*m)/m; k=t.astype(int); f=(t-k)[:,None]; return Q[k]*(1-f)+Q[k+1]*f
nd=lambda A,B: cKDTree(dn(B)).query(dn(A,2))[0].mean()/SP
ln=lambda o: np.linalg.norm(np.roll(o[0],-1,0)-o[0],axis=1).sum()/SP
quiet=lambda *a: None; res={}
for name,kw in [('steps2',dict(tidy=(0.44,0.06,2,2.7,0.5),amin=0)),('steps4',dict(tidy=(0.44,0.06,4,2.7,0.5),amin=0)),('steps8',dict(tidy=(0.44,0.06,8,2.7,0.5),amin=0)),
                ('steps4 N48',dict(tidy=(0.44,0.06,4,2.7,0.5),amin=0,N=48)),('steps2 N48 sig6',dict(tidy=(0.44,0.06,2,2.7,0.5),amin=0,N=48,sig=6.0)),('lam1.3 steps3',dict(tidy=(1.3,0.13,3,2.7,0.5),amin=0)),('lam1.3 steps6 N36',dict(tidy=(1.3,0.13,6,2.7,0.5),amin=0,N=36))]:
    t0=time.time(); kw=dict(kw); N=kw.pop('N',24); sig=kw.pop('sig',3.0)
    try: gd=GD.guided(s0,tgt,c0,N=N,sig=sig,say=quiet,**kw)
    except Exception as e: print(name,'error',repr(e)[:80]); continue
    if gd is None: print('%-18s no way (%.0f s)'%(name,time.time()-t0),flush=True); continue
    st=gd[0]; r=[room(o) for o in st]; way=sum(nd(st[k+1][0],st[k][0]) for k in range(len(st)-1)); L=[ln(o) for o in st]
    print('%-18s %d states, room min %.2f, way %.1f SP, length %.0f / least %.0f / %.0f (%.0f s)'%(name,len(st),min(r),way,L[0],min(L),L[-1],time.time()-t0),flush=True); res[name]=(min(r),way,list(st))
pickle.dump(res,open(sys.argv[2],'wb'))
