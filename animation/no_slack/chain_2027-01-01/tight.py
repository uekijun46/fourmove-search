import sys; sys.path.insert(0,'/home/claude/w16')
import numpy as np, pickle, os
from relax2 import forces
from geom import extract, code, cumlen, zprofile, resample, extract_track_by_position
from scipy.spatial import cKDTree
SP=0.02
dg=lambda P,z:(lambda e:(e,code(e)))(extract(P,z))
def even(P,h):
    Q=np.vstack([P,P[:1]]); d=np.linalg.norm(np.diff(Q,axis=0),axis=1); S=np.r_[0,np.cumsum(d)]; N=int(round(S[-1]/h)); u=np.arange(N)*S[-1]/N
    return np.c_[np.interp(u,S,Q[:,0]),np.interp(u,S,Q[:,1])],u,S[-1]
def lift(P,z,Q):
    """heights of the resampled curve from those of P (same curve, same start)"""
    ex=extract(P,z); return zprofile(Q,[(p[0],)+tuple(p[1:]) for p in ex['passes']],ex['total']) if ex['n'] else np.zeros(len(Q))
def implicit(T,lam):
    """one implicit step of the string tension on an evenly sampled closed curve (stable for every lam)"""
    n=len(T); f=1/(1+lam*(2-2*np.cos(2*np.pi*np.fft.rfftfreq(n)))); return np.fft.irfft(np.fft.rfft(T,axis=0)*f[:,None],n,axis=0)
def rigid(A,B):
    a,b=A.mean(0),B.mean(0); U,_,V=np.linalg.svd((B-b).T@(A-a)); D=np.diag([1,np.sign(np.linalg.det(U@V))]); return (B-b)@(U@D@V)+a
def close(T,ex):
    D=np.roll(T,-1,0)-T; X={}
    for p in ex['passes']: X[p[1]]=T[p[3]]+p[4]*D[p[3]]
    return cKDTree(np.array(list(X.values()))).query(np.array(list(X.values())),k=2)[0][:,1].min()
def first(P,z):
    """the picture with evenly spaced points, as the tightening starts from it"""
    c0=dg(P,z)[1]
    for h in (0.5*SP,0.35*SP,0.25*SP,0.15*SP):
        T,u,L=even(P,h); zz=lift(P,z,T)
        if dg(T,zz)[1]==c0: return T,zz
    raise AssertionError('resampling')
def back(start,Q,far):
    """for the points Q[far] of a curve that has not moved there: the points of the curve start at the same place along the curve.
    The nearest point alone can be a point of another strand where two strands lie close together; so the place along the curve is
    followed from point to point (in a piece that has not moved, start and Q run along each other at the same speed)"""
    tg=lambda X_: (lambda v: v/np.maximum(np.linalg.norm(v,axis=1),1e-12)[:,None])(np.roll(X_,-1,0)-np.roll(X_,1,0))
    if not isinstance(start,tuple): D_,_,LD=even(start,0.04*SP); start=(D_,LD,tg(D_),cKDTree(D_))
    D_,LD,tD,tree=start; ND=len(D_); n=len(Q); tQ=tg(Q); d_,i_=tree.query(Q,k=8); al=np.einsum('nkd,nd->nk',tD[i_],tQ)>0.7; j_=np.where(al.any(1),al.argmax(1),0); near=i_[np.arange(n),j_]
    step=np.linalg.norm(np.roll(Q,-1,0)-Q,axis=1).mean()/(LD/ND); N_=D_[near].copy(); idx=np.arange(n)
    if not far.any(): return N_
    if far.all(): runs=[idx]
    else:
        s0=int(np.argmin(far)); order=np.roll(idx,-s0); f=far[order]; runs=[]; cur=[]
        for k,ok in zip(order,f):
            if ok: cur.append(k)
            elif cur: runs.append(np.array(cur)); cur=[]
        if cur: runs.append(np.array(cur))
    cyc=lambda x: (x+ND/2)%ND-ND/2
    for r in runs:
        o=near[r]-step*np.arange(len(r)); o=o[0]+cyc(o-o[0]); sh=np.median(o); p=sh                    # the shift that most points of the piece agree on
        for m,k in enumerate(r):
            p=sh+step*m if m==0 else p+step; c=i_[k]; dd=np.abs(cyc(c-p)); a_=int(np.argmin(dd))
            if dd[a_]<3*step: p=p+cyc(c[a_]-p)
            N_[k]=D_[int(round(p))%ND]
    return N_
def finish(T,zz,start,wfun,c0,n0):
    """the end of a tightening: a light smoothing; with wfun, the part that stays is put back exactly on the curve at the start"""
    from scipy.ndimage import gaussian_filter1d
    Q=gaussian_filter1d(T,1.6,axis=0,mode='wrap')
    if wfun is not None:
        w_=wfun(T)[:,None]; Q=T+w_*(Q-T); lo_=w_.min(); far=float(os.environ.get('FAR','0.3'))
        if lo_<=0:                                                  # the part that stays is put back exactly (only where it has hardly moved)
            b_=(w_<=0).astype(float); N_=back(start,Q,b_[:,0]>0); Q=Q+b_*(N_-Q)      # (it has been put back after every batch; where the curve may move a little, it keeps its way)
        else:                                                       # far from the arc the curve goes only a part of its way
            N_=back(start,Q,np.zeros(len(Q),bool)); f_=far+(1-far)*(w_-lo_)/max(1e-9,1-lo_); Q2=N_+f_*(Q-N_); e3=extract(Q2,zz)
            if e3['n']==n0 and code(e3)==c0: Q=Q2
            else: print('   far part: the mixed picture is another diagram, left as it is',flush=True)
    e2=extract(Q,zz)
    if e2['n']==n0 and code(e2)==c0 and (e2['n']<2 or close(Q,e2)>=0.9*min(close(T,extract(T,zz)),1.9*SP)):   # the crossings do not come closer by the smoothing
        zq=zprofile(Q,e2['passes'],e2['total'])
        if dg(Q,zq)[1]==c0: return Q,zq
    return T,zz
def tighten(P,z,steps=1500,rep=2.6,mask=None,tol=1e-4,phases=((0.44,0.06,160),(1.3,0.13,2400),(0.44,0.05,600)),xx=4.2,ang=float(os.environ.get('ANG','0')),wfun=None):
    """string tension plus repulsion at distance rep*SP; a batch is taken only if the diagram is unchanged"""
    ex0,c0=dg(P,z)
    for h in (0.5*SP,0.35*SP,0.25*SP,0.15*SP):
        T,u,L=even(P,h); zz=lift(P,z,T)
        if dg(T,zz)[1]==c0: break
    else: raise AssertionError('resampling')
    h=0.5*SP; out=[(T,zz)]; Ls=[L]
    start=T.copy(); cache=[None]
    lone=False
    for lam,fr,steps in phases:
        if lone: break
        a=1.0; n0=len(Ls); it=0
        while it<steps:
            ex=extract(T,zz); T0,z0=T.copy(),zz.copy()
            w_=None if wfun is None else wfun(T)[:,None]                                   # where the curve may move (1) and where it stays (0)
            for _ in range(8):
                s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(np.vstack([T,T[:1]]),axis=0),axis=1))]; tot=s[-1]; s=s[:-1]
                F,G=forces(T,s,tot,ex,SP,rep,rep+.6,ang,(),3.0,xx=xx); V=implicit(T,lam)-T+fr*F+G; m=np.linalg.norm(V,axis=1); V*=np.minimum(1,0.25*SP/np.maximum(m,1e-12))[:,None]; T=T+a*V*(1 if w_ is None else w_)
            it+=8; e2=extract(T,zz); ok=e2['n']==ex['n'] and code(e2)==c0
            if ok and ex['n']>1:                                   # crossings that come too close: smaller steps
                g0,g1=close(T0,ex),close(T,e2); ok=g1>1.9*SP or g1>=g0*0.999
            if ok:
                Q,u,L=even(T,h)
                if wfun is not None:                               # where the curve stays, it is put back on the curve at the start after every batch (the resampling rounds corners a little each time)
                    fm=wfun(Q)<=0
                    if fm.any():
                        if cache[0] is None: D_,_,LD=even(start,0.04*SP); tg_=lambda X_: (lambda v: v/np.maximum(np.linalg.norm(v,axis=1),1e-12)[:,None])(np.roll(X_,-1,0)-np.roll(X_,1,0)); cache[0]=(D_,LD,tg_(D_),cKDTree(D_))
                        Q[fm]=back(cache[0],Q,fm)[fm]
                zq=zprofile(Q,e2['passes'],e2['total']); ok=dg(Q,zq)[1]==c0
            if not ok:
                T,zz=T0,z0; a*=0.6
                if a<0.05: break
                continue
            if len(Q)==len(T0) and wfun is None: Q=rigid(T0,Q)
            T,zz=Q,zq; Ls.append(L); a=min(1.0,a*1.15)
            if ex0['n']==1:                                        # one crossing: both loops stay visible
                p_=[p[0] for p in e2['passes']]; x_=abs(p_[1]-p_[0])/e2['total']
                if min(x_,1-x_)<0.33 and L<0.8*Ls[0]: T,zz=T0,z0; lone=True; break
            if it%16==0: out.append((T,zz))
            if len(Ls)-n0>25 and abs(Ls[-25]-L)<0.004*L: break
    T,zz=finish(T,zz,start,wfun,c0,ex0['n'])
    out.append((T,zz)); return out,Ls


def taut_arc(Rr, rest, zrest, lifted, rep=2.7, iters=900):
    """the arc Rr (ends fixed) made taut while the rest of the curve stays where it is; the diagram does not change.  Natural scale"""
    from move import resample_open
    h=0.5*SP; ln=lambda q: np.linalg.norm(np.diff(q,axis=0),axis=1).sum()
    def build(arc): return np.vstack([arc[:-1],rest[:-1]]), np.r_[lifted(len(arc))[:-1],zrest[:-1]]
    arc=resample_open(Rr,max(8,int(ln(Rr)/h)+1)); P,z=build(arc); ex0=extract(P,z); c0=code(ex0); a=1.0; L=[ln(arc)]; first=arc.copy()
    for it in range(iters//6):
        arc0=arc.copy(); P,z=build(arc); ex=extract(P,z); m=len(arc)-1
        if ex['n']!=ex0['n']: break
        for _ in range(6):
            P,z=build(arc); s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(np.vstack([P,P[:1]]),axis=0),axis=1))]; tot=s[-1]; s=s[:-1]
            F,G=forces(P,s,tot,ex,SP,rep,rep+.6,0.0,(),3.0,xx=4.2); V=0.5*((arc[:-2]+arc[2:])/2-arc[1:-1])+0.10*F[1:m]; V[0]=V[-1]=0          # the directions at the two ends stay
            n_=np.linalg.norm(V,axis=1); V*=np.minimum(1,0.25*SP/np.maximum(n_,1e-12))[:,None]; arc[1:-1]+=a*V
        new=resample_open(arc,max(8,int(ln(arc)/h)+1)); P,z=build(new); e2=extract(P,z)
        if e2['n']!=ex0['n'] or code(e2)!=c0:
            arc=arc0; a*=0.6
            if a<0.05: break
            continue
        arc=new; L.append(ln(arc)); a=min(1.0,a*1.15)
        if len(L)>12 and L[-12]-L[-1]<0.004*L[-1]: break
    return arc, L[0]/SP, L[-1]/SP
