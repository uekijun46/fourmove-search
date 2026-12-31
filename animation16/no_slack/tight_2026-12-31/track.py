import pickle,numpy as np,sys; sys.path.insert(0,'/home/claude/w16')
from geom import extract
from scipy.optimize import linear_sum_assignment
from embed_arcs import simple
def X(r):
    P,z=r['P'].astype(float),r['z'].astype(float); ex=extract(P,z); D=np.roll(P,-1,0)-P; o={}
    for p in ex['passes']: o.setdefault(p[1],P[p[3]]+p[4]*D[p[3]])
    return np.array([o[c] for c in sorted(o)]),P
for D in ('w16a','w16t'):
    res=[]
    for k in range(1,17):
        F=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb')); run=[]
        for i,r in enumerate(F+[None]):
            t=r is not None and any(s in r['meta'][0][1] for s in ('形を整える','弛みを縮める'))
            if t: run.append(i)
            elif run:
                fr=[F[j] for j in range(max(run[0]-1,0),run[-1]+1)]; run=[]
                cur,P0=X(fr[0]); st=cur.copy(); path=0; big=[]
                for q in fr[1:]:
                    n,P=X(q)
                    if len(n)!=len(cur): break
                    d=np.linalg.norm(cur[:,None]-n[None],axis=2); a,b=linear_sum_assignment(d); step=d[a,b]; big.append(step.max()); cur=n[b]
                d=cur-st; d-=np.median(d,0); size=np.ptp(P0,axis=0).max(); res.append((np.median(np.linalg.norm(d,axis=1))/size,np.linalg.norm(d,axis=1).max()/size,len(fr)-1,max(big)/size if big else 0))
    r=np.array(res); print(D,'scenes',len(r),'median crossing shift %.3f, largest shift: median %.2f max %.2f (diagram = 1); frames median %d; fastest step per frame: median %.3f max %.3f'%(np.median(r[:,0]),np.median(r[:,1]),r[:,1].max(),np.median(r[:,2]),np.median(r[:,3]),r[:,3].max()))
    n=sum(len(pickle.load(open(f'{D}/part_{k:02d}.pkl','rb'))) for k in range(18)); print('   raw frames',n)
