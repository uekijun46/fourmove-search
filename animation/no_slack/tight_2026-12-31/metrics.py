"""measures of how a version looks: python3 metrics.py DIR part ...   (frames as written by the motion program or after annotation)"""
import sys,pickle,numpy as np
from scipy.spatial import cKDTree
W_,H_=1920,1080; x0,y0,x1,y1=60,40,1440,918
def mask(r): return np.unpackbits(np.asarray(r['hl']))[:len(r['P'])].astype(bool)
def dense(P,n=4000):
    Q=np.vstack([P,P[:1]]).astype(float); d=np.linalg.norm(np.diff(Q,axis=0),axis=1); S=np.r_[0,np.cumsum(d)]; u=np.linspace(0,S[-1],n,endpoint=False); return np.c_[np.interp(u,S,Q[:,0]),np.interp(u,S,Q[:,1])]
def run(P,m):
    n=len(P); idx=np.nonzero(m)[0]; st=[i for i in idx if not m[(i-1)%n]]; return np.array([P[(st[0]+t)%n] for t in range(len(idx))]).astype(float)
def corner(Q,s):
    Q=Q*s; S=np.r_[0,np.cumsum(np.linalg.norm(np.diff(Q,axis=0),axis=1))]
    if S[-1]<60: return 0.0,0.0
    u=np.arange(0,S[-1],12.0); R=np.c_[np.interp(u,S,Q[:,0]),np.interp(u,S,Q[:,1])]; v=np.diff(R,axis=0); a=np.arctan2(v[:,1],v[:,0]); dt=np.degrees((np.diff(a)+np.pi)%(2*np.pi)-np.pi); return (np.abs(dt).max() if len(dt) else 0.0),np.abs(dt).sum()-abs(dt.sum())
D=sys.argv[1]; land=[]; mid=[]; far=[]; near=[]; camonly=0; outmove=0; tot=0; tidyfr=0; steps=[]; lens=[]
for k in map(int,sys.argv[2:]):
    F=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb')); n=len(F); tot+=n
    K=['T' if '弛み' in r['meta'][0][1] else ('A' if r.get('tint') is not None else ('4' if r['meta'][0][1].startswith('第') and '手の' not in r['meta'][0][1] else 'o')) for r in F]
    Dn=[dense(r['P']) for r in F]; prev=None
    for i in range(1,n):
        a,b=F[i-1],F[i]; dw=cKDTree(Dn[i-1][::4]).query(Dn[i][::4])[0]*b['s']; cam=np.linalg.norm(b['c']-a['c'])*b['s']+abs(b['s']/a['s']-1)*500
        if cam>0.5 and dw.max()<0.5: camonly+=1
        Q=(Dn[i]-b['c'])*b['s']; out=(np.abs(Q[:,0])>(x1-x0)/2+6)|(np.abs(Q[:,1])>(y1-y0)/2+6)
        if out.any() and (cKDTree(Dn[i-1]).query(Dn[i][out])[0]*b['s']).max()>1.5: outmove+=1
        if K[i]=='T' and K[i-1]=='T': steps.append(float(np.percentile(dw,95)))
    runs=[]; i=0
    while i<n:
        j=i
        while j+1<n and K[j+1]==K[i]: j+=1
        runs.append((K[i],i,j)); i=j+1
    last=None
    for kd,a,b in runs:
        if kd=='A':
            hs=[t for t in range(a,b+1) if F[t].get('hl') is not None and mask(F[t]).any()]
            if not hs: continue
            old=run(F[hs[0]]['P'],mask(F[hs[0]])); new=run(F[hs[-1]]['P'],mask(F[hs[-1]])); last=(old,new); land.append(corner(new,F[hs[-1]]['s']))
            mv=[t for t in hs[1:] if np.linalg.norm(Dn[t]-Dn[t-1],axis=1).max()>1e-9]; cs=[corner(run(F[t]['P'],mask(F[t])),F[t]['s']) for t in mv[len(mv)//4:3*len(mv)//4:2]]
            if cs: mid.append((max(c[0] for c in cs),max(c[1] for c in cs)))
        elif kd=='T' and b-a>=6:
            tidyfr+=b-a+1
            if last is not None:
                old,new=last; scr=lambda r,X_: (X_-r['c'])*r['s']; T0=scr(F[a],Dn[a]); T1=scr(F[b],Dn[b]); size=np.ptp(T0,axis=0).max(); d0=np.minimum(cKDTree(old).query(Dn[a])[0],cKDTree(new).query(Dn[a])[0])*F[a]['s']; dv=cKDTree(T1).query(T0)[0]; fa=d0>0.25*size; ne=d0<0.10*size
                if fa.sum()>50 and ne.sum()>50: far.append(100*np.percentile(dv[fa],90)/size); near.append(100*np.percentile(dv[ne],90)/size)
            last=None
        elif kd=='4': last=None
L=np.array(land); Mi=np.array(mid); st=np.array(steps)
print(f'{D} parts {sys.argv[2:]}: {tot} frames, {len(L)} arc moves, tidying {tidyfr} frames')
print('  arc laid down: corner (>40 deg within 12 px) %d, back-and-forth (>90 deg extra) %d of %d'%((L[:,0]>40).sum(),(L[:,1]>90).sum(),len(L)))
print('  arc on its way: corner %d, back-and-forth %d of %d'%((Mi[:,0]>40).sum(),(Mi[:,1]>90).sum(),len(Mi)))
if far: print('  tidying after an arc move, motion on the screen in %% of the picture: far from the arc median %.1f, largest %.1f; near the arc median %.1f, largest %.1f (%d scenes)'%(np.median(far),max(far),np.median(near),max(near),len(far)))
print('  frames in which only the view moves: %d; frames in which the curve moves outside the picture area: %d'%(camonly,outmove))
if len(st)>6:
    k_=(st[1:]>0.3*np.median(st[st>0]))&(st[:-1]>0.3*np.median(st[st>0])); r=(st[1:]/np.maximum(st[:-1],1e-6))[k_]; print('  tidying: step ratio between consecutive frames, 95th percentile %.2f (1 = even; frames of slow start, slow end and rest left out)'%np.percentile(np.maximum(r,1/np.maximum(r,1e-6)),95))
