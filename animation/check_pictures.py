"""the picture itself, along all strands: (a) an arc in front is unbroken over its whole length; (b) an arc behind is hidden exactly near the strands that cross it;
(c) every other strand is drawn, except near a crossing where it is under, or near the arc in front of it; (d) at every crossing the strand on top has its own colour and
the other one is cut on both sides.   check_pictures.py DIR part..."""
import sys, pickle, numpy as np, fastgeom, render16 as X, render2 as R
from scipy.spatial import cKDTree
D=sys.argv[1]; L_=[len(pickle.load(open(f'{D}/part_{j:02d}.pkl','rb'))) for j in range(18)]
for k in map(int,sys.argv[2:]):
    p=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb')); n0=sum(L_[:k]); bad=[]; seen=None; drawn=cross=0
    for i,r in enumerate(p):
        if r.get('explain') or 'blend' in r: continue
        if r['cut'] is not None and np.unpackbits(r['cut']).any(): continue
        for zk in ('z','z2'):
            if zk not in r: continue
            key=(r['P'].tobytes(),r[zk].tobytes(),tuple(r['c']),r['s'],float(r['tint_a'])>.99)
            if zk=='z' and key==seen: continue
            if zk=='z': seen=key
            q=dict(r); q['z']=r[zk]; q.pop('z2',None); q.update(rings=[],arrows=(),marks=(),glow_a=0.0,dim=0.0,inset=0.0,face=None,band=None,goal=None)
            if q.get('hl2') is not None: pass
            if not r.get('under'): q['tint']=None
            elif r['tint_a']<.99: q['tint_a']=1.0
            a=X.arr(X.draw_body(q,q))[:,:,:3].astype(int); drawn+=1; mn=a.min(2); sat=a.max(2)-mn
            P=q['P'].astype(float); z=q['z'].astype(float); n=len(P); hl=X.mask(q['hl'],n); P,z,(hl,_,_)=X.prepare(q,P,z,[hl,None,None],q['s'])
            hl=np.zeros(len(P),bool) if hl is None else hl; cam=R.Camera(); cam.c,cam.s=q['c'],q['s']; Q=cam.T(P); N=len(Q)
            step=np.linalg.norm(np.roll(Q,-1,0)-Q,axis=1); m=np.maximum(1,np.ceil(step/3).astype(int)); seg=np.repeat(np.arange(N),m); off=np.concatenate([(np.arange(c)+.5)/c for c in m]); S=Q[seg]+off[:,None]*(np.roll(Q,-1,0)-Q)[seg]
            h=hl[seg]; ok=(S[:,0]>6)&(S[:,0]<X.X0-6)&(S[:,1]>6)&(S[:,1]<X.Y1-6); xi=np.clip(np.round(S[:,0]).astype(int),1,R.W-2); yi=np.clip(np.round(S[:,1]).astype(int),1,R.H-2)
            nb=lambda A,f: f(np.stack([A[yi+dy,xi+dx] for dy in(-1,0,1) for dx in(-1,0,1)]),axis=0)
            dark=nb(mn,np.min)<110; colour=nb(sat,np.max)>90; mode=r.get('mode')
            I,T,J,U=fastgeom.intersections(P); C=Q[I]+T[:,None]*(np.roll(Q,-1,0)-Q)[I] if len(I) else np.zeros((0,2)); cross+=len(I)
            zI=z[I]+T*(np.roll(z,-1)[I]-z[I]); zJ=z[J]+U*(np.roll(z,-1)[J]-z[J]); dC=cKDTree(C).query(S)[0] if len(C) else np.full(len(S),1e9)
            def add(what,w):
                if w.any(): t=np.nonzero(w)[0]; bad.append((n0+i,zk,mode,what,int(w.sum()),S[t[len(t)//2]].round().astype(int).tolist()))
            two=q.get('hl2') is not None
            if h.any() and mode=='front': add('arc in front broken',ok&h&~colour)
            if h.any() and not h.all() and mode in('front','behind'):
                d=cKDTree(S[~h]).query(S)[0]
                if mode=='behind': add('arc behind missing',ok&h&~colour&(d>14)); add('arc behind visible at a crossing',ok&h&colour&(d<1.2)&np.isin(np.arange(len(S)),[int(np.argmin(np.linalg.norm(S-c,axis=1)+1e6*~h)) for c,x,y in zip(C,I,J) if hl[x]!=hl[y]]) & (cKDTree(Q[[t for t in np.nonzero(hl!=np.roll(hl,1))[0]]]).query(S)[0]>10))
                e=cKDTree(S[h]).query(S)[0]; add('strand missing',ok&~h&~dark&(dC>17)&((e>14) if mode=='front' else True))
            elif not h.any(): add('strand missing',ok&~dark&(dC>17))
            if len(C):
                tr=cKDTree(C); near=tr.query(C,k=min(2,len(C)))[0]; near=near[:,1] if near.ndim>1 and near.shape[1]>1 else np.full(len(C),1e9)
                cum=np.r_[0,np.cumsum(step)]; tot=cum[-1]
                def at(s): s%=tot; t=min(int(np.searchsorted(cum,s,'right'))-1,N-1); return Q[t]+(s-cum[t])/max(step[t],1e-9)*(Q[(t+1)%N]-Q[t])
                for x,(c,a_,t,b_,u) in enumerate(zip(C,I,T,J,U)):
                    if not(30<c[0]<X.X0-30 and 30<c[1]<X.Y1-30): continue
                    if (min(a_,b_),max(a_,b_)) in X.HOOK[0]: continue
                    o,un=((a_,t),(b_,u)) if zI[x]>zJ[x] else ((b_,u),(a_,t)); so=cum[o[0]]+o[1]*step[o[0]]; su=cum[un[0]]+un[1]*step[un[0]]
                    f=lambda v:(int(round(v[1])),int(round(v[0]))); box=lambda A,v,g:g(A[f(v)[0]-1:f(v)[0]+2,f(v)[1]-1:f(v)[1]+2])
                    if any(box(mn,at(so+w),np.min)>150 for w in(-6,-3,0,3,6)) and (near[x]>26 or hl[o[0]]): bad.append((n0+i,zk,mode,'strand on top broken',1,c.round().astype(int).tolist()))
                    if hl[o[0]]!=hl[un[0]] and not two and mode in('front','behind') and (box(sat,c,np.max)>90)!=bool(hl[o[0]]) and not(mode=='behind' and np.min(np.linalg.norm(Q[np.nonzero(hl!=np.roll(hl,1))[0]]-c,axis=1))<10): bad.append((n0+i,zk,mode,'wrong strand on top',1,c.round().astype(int).tolist()))
                    e1=Q[(o[0]+1)%N]-Q[o[0]]; e2=Q[(un[0]+1)%N]-Q[un[0]]; sn=abs(e1[0]*e2[1]-e1[1]*e2[0])/np.linalg.norm(e1)/np.linalg.norm(e2)
                    if near[x]>26 and sn>.6:
                        for w in(-1,1):
                            v=at(su+w*6.5/sn)
                            if mn[f(v)]<140: 
                                if cKDTree(S[h]).query(v)[0]>8 if h.any() else True: bad.append((n0+i,zk,mode,'no gap',1,c.round().astype(int).tolist()))
    import collections
    print(k,'pictures',drawn,'crossings',cross,'flags',dict(collections.Counter(b[3] for b in bad)),flush=True); pickle.dump(bad,open(f'/tmp/b2_{k:02d}.pkl','wb'))
