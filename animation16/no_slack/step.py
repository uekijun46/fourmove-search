import pickle,sys,numpy as np
from scipy.spatial import cKDTree
def dense(P,s):
    Q=np.vstack([P,P[:1]]); d=np.linalg.norm(np.diff(Q,axis=0),axis=1); S=np.r_[0,np.cumsum(d)]; u=np.arange(0,S[-1],2/s); return np.c_[np.interp(u,S,Q[:,0]),np.interp(u,S,Q[:,1])]
top=[]
for k in range(3,18):
    F=pickle.load(open(f'/home/claude/w16/{sys.argv[1]}/part_{k:02d}.pkl','rb'))
    for i in range(1,len(F)):
        a,b=F[i-1],F[i]
        if not all('弛み' in r['meta'][0][1] for r in (a,b)): continue
        s=b['s']; 
        if abs(np.ptp(a['P'],axis=0).max()/np.ptp(b['P'],axis=0).max()-1)>.3: continue
        A,B=dense(a['P'].astype(float),s),dense(b['P'].astype(float),s); top.append((round(float(max(cKDTree(A).query(B)[0].max(),cKDTree(B).query(A)[0].max())*s),1),k,i))
v=[t[0] for t in top]; print('   ',sys.argv[1],'steps p95 %.1f'%np.percentile(v,95),sorted(top)[::-1][:5])
