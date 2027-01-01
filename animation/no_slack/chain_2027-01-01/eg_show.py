"""eg_show.py UNI OUT.png [W]: the ends of the prescribed arcs of the pictures UNI: for each arc, the picture before (black, the arc red)
and the place of the arc afterwards (blue), around both ends (window of W SP)"""
import sys, pickle, numpy as np
sys.path.insert(0,'/tmp/tight'); import bclib as BC
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
U=pickle.load(open(sys.argv[1],'rb')); pics=U['pics']; g=U['g']; SP=0.02*g; W=float(sys.argv[3]) if len(sys.argv)>3 else 6
def arcs(cur,tgt):
    d=cKDTree(BC.dense(tgt,12)).query(cur)[0]; off=d>0.12*SP; n=len(cur); s0=int(np.argmax(~off)); idx=(s0+np.arange(n))%n; f=off[idx]; runs=[]; i=0
    while i<n:
        if not f[i]: i+=1; continue
        j=i
        while j<n and f[j]: j+=1
        runs.append((i,j)); i=j
    i,j=max(runs,key=lambda t:t[1]-t[0]); return idx[i:j]
def unders(P,z):
    """points of the polyline at which it passes under another strand: list of (index, point)"""
    n=len(P); out=[]; d=np.roll(P,-1,0)-P
    for i in range(n):
        r=d[i]; q=P-P[i]; den=r[0]*d[:,1]-r[1]*d[:,0]
        with np.errstate(divide='ignore',invalid='ignore'):
            t=(q[:,0]*d[:,1]-q[:,1]*d[:,0])/den; u=(q[:,0]*r[1]-q[:,1]*r[0])/den
        ok=(np.abs(den)>1e-15)&(t>=0)&(t<1)&(u>=0)&(u<1); ok[[i,(i+1)%n,(i-1)%n]]=False
        for j in np.where(ok)[0]: out.append((i,P[i]+t[j]*r,z[i]<z[j]))
    return out
r=len(pics)-1; fig,ax=plt.subplots(r,2,figsize=(11,5.2*r),squeeze=False)
for k in range(r):
    (cur,zc),(tgt,zt)=pics[r-k],pics[r-k-1]; a=arcs(cur,tgt); b=arcs(tgt,cur); X=unders(cur,zc)
    for e,col in ((a[0],0),(a[-1],1)):
        x=ax[k][col]; c=cur[e]; C=np.vstack([cur,cur[:1]]); x.plot(C[:,0],C[:,1],'k-',lw=1.6); x.plot(cur[a,0],cur[a,1],'r-',lw=3,alpha=.8); x.plot(tgt[b,0],tgt[b,1],'b-',lw=2,alpha=.7)
        for i,p,un in X: x.plot(p[0],p[1],'o',ms=7,mfc='none',mec='g' if un else 'gray')
        x.plot(c[0],c[1],'r*',ms=14); x.plot(tgt[b[[0,-1]],0],tgt[b[[0,-1]],1],'b*',ms=9); x.set_xlim(c[0]-W*SP,c[0]+W*SP); x.set_ylim(c[1]-W*SP,c[1]+W*SP); x.set_aspect('equal'); x.set_xticks(np.arange(c[0]-W*SP,c[0]+W*SP+1e-9,SP)); x.set_yticks(np.arange(c[1]-W*SP,c[1]+W*SP+1e-9,SP)); x.set_xticklabels([]); x.set_yticklabels([]); x.grid(alpha=.25); x.set_title('arc %d, %s end (grid 1 SP)'%(k+1,'first' if col==0 else 'last'),fontsize=9)
fig.savefig(sys.argv[2],dpi=70,bbox_inches='tight')
