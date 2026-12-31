import sys, pickle, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
from scipy.spatial import cKDTree
import bclib as B
SP=0.02
def walk(P,i,s,w):
    n=len(P); j=i; d=0.0
    while d<w:
        k=(j+s)%n; d+=np.linalg.norm(P[k]-P[j]); j=k
    return j
def turn(P,i,w):
    a,b=walk(P,i,-1,w),walk(P,i,1,w); v1,v2=P[i]-P[a],P[b]-P[i]; return np.degrees(np.arccos(np.clip(v1@v2/np.linalg.norm(v1)/np.linalg.norm(v2),-1,1)))
files=sys.argv[2:]; fig,ax=plt.subplots(1,len(files),figsize=(7*len(files),7))
for A,f in zip(np.atleast_1d(ax),files):
    u=pickle.load(open(f,'rb')); g=u['g']; X0=u['pics'][-1][0]/g; X1=u['pics'][-2][0]/g
    off=cKDTree(B.dense(X1,12)).query(X0)[0]>0.15*SP; off1=cKDTree(B.dense(X0,12)).query(X1)[0]>0.15*SP
    C=np.vstack([X0,X0[:1]]); A.plot(C[:,0],C[:,1],'k-',lw=1); A.plot(X0[off,0],X0[off,1],'r.',ms=3); A.plot(X1[off1,0],X1[off1,1],'b.',ms=2)
    t=np.array([turn(X0,i,1.0*SP) for i in range(len(X0))]); s=t>40; A.plot(X0[s,0],X0[s,1],'o',mfc='none',mec='orange',ms=9)
    A.set_aspect('equal'); A.set_title(f.split('/')[-1]+'  sharp points (turn>40 within 1 SP): %d, max %.0f'%(s.sum(),t.max())); A.axis('off')
plt.tight_layout(); plt.savefig(sys.argv[1],dpi=80)
