"""The animation with local tidying: after an arc move only the neighbourhood of the old and the new place of the arc is tightened and
smoothed, the rest of the curve stays where it is; the view stays fixed while an arc moves and changes only together with a tidying,
if at all; the arc is laid down as a smooth curve at the place where it stays; every frame is kept (no uneven steps)."""
import sys,os,pickle,numpy as np,math,inspect,re
import anim_tight as T
from anim_tight import M,A,G,SP,REP,extract,quality,cumlen,first,tighten
import straight as W
from scipy.spatial import cKDTree
from move import resample_open
X=M.X; env=lambda k,d: float(os.environ.get(k,d))
R0,R1,EXT,MARG,WMIN=env('LOC0','3'),env('LOC1','10'),env('EXT','30'),env('MARG','4'),env('WMIN','0.2')
ACTIVE=[None]; LOG=[]; SHAPE=[]; ln=lambda q: np.linalg.norm(np.diff(q,axis=0),axis=1).sum(); cum=lambda q: np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
FILL,FILLW=env('FILL','0'),env('FILLW','0.35')
def weights(act,r0=None,r1=None):
    tr=cKDTree(act); r0=R0 if r0 is None else r0; r1=R1 if r1 is None else r1
    def w(Tp):
        x=np.clip((r1-tr.query(Tp)[0]/SP)/(r1-r0),0,1); v=WMIN+(1-WMIN)*x*x*(3-2*x)
        # a short piece of the curve that would stay between two pieces that move (the far end of a loop) moves too: held at its
        # tip while its two legs are pulled, the loop would become a spike
        n=len(Tp); fix=v<=0
        if FILL>0 and fix.any() and not fix.all():
            ds=np.linalg.norm(np.roll(Tp,-1,0)-Tp,axis=1)/SP; i0=int(np.argmin(fix)); idx=np.roll(np.arange(n),-i0); f=fix[idx]; k=0
            while k<n:
                if not f[k]: k+=1; continue
                j=k
                while j<n and f[j]: j+=1
                if ds[idx[k:j]].sum()<FILL:
                    m_=max(1,int(round(2.0/max(ds.mean(),1e-9)))); sel=idx[np.arange(k-m_,j+m_)%n]; v[sel]=np.maximum(v[sel],FILLW)
                k=j
        return v
    return w
# ---- several arc moves in a row: after each of them only the arc itself and its nearest surroundings are tidied (LIGHT); the places
#      of all these arcs are tidied together after the last one.  Otherwise a tidying can push strands one way and the next one back
LIGHT,LR0,LR1,LIGHTMAX=int(env('LIGHT','1')),env('LR0','2'),env('LR1','5'),env('LIGHTMAX','3'); LIGHTTURN=env('LIGHTTURN','100'); SPIKE=env('SPIKE','120'); ACC=[]; NEXT=[None]
light=lambda: bool(LIGHT) and NEXT[0] is not None
SMO,SMOCAP=env('SMOOTH','6'),env('SMOOTHCAP','1.5')
def smooth_all(st):
    """the wiggles of the whole curve are taken out, without moving it: a filter along the curve that keeps the long waves (2G - GG with
    a Gaussian G of SMO points, half a SP each), and no point goes further than SMOCAP SP.  Taken only if the diagram is the same and the
    crossings and strands do not come closer.  Returns the new picture and a line for the log"""
    import tight as TG
    from scipy.ndimage import gaussian_filter1d
    if SMO<=0: return st,'no smoothing'
    P0,z0=st; g=G[0]; ex0,c0=TG.dg(P0,z0); qd=quality(P0*g,z0,SP*g); q0=qd['score']; cl0=TG.close(P0,ex0) if ex0['n']>1 else 9.0
    rough=lambda X_: float(np.degrees(np.abs(np.arctan2(*(lambda t: (t[:-1,0]*t[1:,1]-t[:-1,1]*t[1:,0],(t[:-1]*t[1:]).sum(1)))(np.diff(np.vstack([X_,X_[:2]]),axis=0)))).mean()))
    def ok(Q):
        e2=TG.extract(Q,z0)
        if e2['n']!=ex0['n'] or TG.code(e2)!=c0: return None
        if ex0['n']>1 and TG.close(Q,e2)<0.9*min(cl0,1.9*SP): return None
        zq=TG.zprofile(Q,e2['passes'],e2['total'])
        if TG.dg(Q,zq)[1]!=c0: return None
        q_=quality(Q*g,zq,SP*g); q1=q_['score']; return None if q1<min(q0,0.8)-0.05 or q_['dss']<0.95*min(qd['dss'],2.0) else (zq,q1)
    def disp(sm):
        G1=lambda X_: gaussian_filter1d(X_,sm,axis=0,mode='wrap'); A1=G1(P0); D=2*A1-G1(A1)-P0; m=np.linalg.norm(D,axis=1); return D*np.minimum(1,SMOCAP*SP/np.maximum(m,1e-12))[:,None]
    line=lambda Q,q1,what: 'smoothed (%s): points moved by up to %.2f SP (mean %.2f), mean turn per point %.1f -> %.1f degrees, quality %.2f -> %.2f'%(what,np.linalg.norm(Q-P0,axis=1).max()/SP,np.linalg.norm(Q-P0,axis=1).mean()/SP,rough(P0),rough(Q),q0,q1)
    for sm,al in ((SMO,1.0),(SMO,0.6)):
        Q=P0+al*disp(sm); r=ok(Q)
        if r is not None: return (Q,r[0]),line(Q,r[1],'width %.1f SP, %.1f'%(sm/2,al))
    n=len(P0); K=max(8,n//40); idx=np.arange(n); Q=P0.copy(); best=None; took=0; D=disp(SMO)       # piece by piece, where the whole curve at once is not possible
    for k in range(K):
        d_=np.abs((idx-(k+0.5)*n/K+n/2)%n-n/2)/(n/K); w=np.where(d_<1,0.5*(1+np.cos(np.pi*d_)),0.0)   # windows that add up to one
        for al in (1.0,0.5):
            C=Q+al*w[:,None]*D; r=ok(C)
            if r is not None: Q=C; best=r; took+=1; break
    if best is not None: return (Q,best[0]),line(Q,best[1],'width %.1f SP, %d of %d pieces'%(SMO/2,took,K))
    return st,'smoothing not possible'
def local_states(Pn,z,act):
    """the tidying near the points act (natural scale); far from them the curve stays"""
    import tight as TG
    lt=light(); r0,r1=(LR0,LR1) if lt else (R0,R1)
    if not lt and ACC: act=np.vstack([a_/G[0] for a_ in ACC]+[act])         # the last arc of a row: the places of all of them
    wf=weights(act,r0,r1); out,Ls=tighten(Pn,z,rep=REP,phases=((0.44,0.06,96),(1.3,0.13,int(env('LOCSTEPS','640'))),(0.44,0.05,160)),wfun=wf)
    g=G[0]; qn=lambda o: quality(o[0]*g,o[1],SP*g,near=act*g,near_r=r1+3)           # near the place of the tidying
    Q_=[qn(o) for o in out]; sp_=[float(turns(np.vstack([o[0],o[0][:4]])*g,g,1.0)[1].max()) for o in out]; smax=max(sp_[0],SPIKE)+5     # the sharpest turn of the whole curve within 1 SP
    for q,v in zip(Q_,sp_): q['spike']=v
    good=lambda q: q['dss']>=0.9*min(Q_[0]['dss'],2.0) and q['score']>=min(Q_[0]['score'],0.8)-0.1 and q['spike']<=smax
    way=np.array([np.linalg.norm(o[0][:,None]-out[0][0][None],axis=2).min(1).max() if len(o[0])<4000 else 0 for o in out])/SP   # how far the curve has gone
    cap=LIGHTMAX if lt else env('LOCMAX','10'); ks=[i for i,q in enumerate(Q_) if good(q) and (cap<=0 or way[i]<=cap or i==0)]
    k_=max(ks)                                                    # a state in which strands come close to each other is not taken
    if lt and k_<len(out)-1:                                      # a light tidying must not leave a tight curl (the hook at an end of the arc): it goes on until the sharpest turn near the arc is gone
        tr_=cKDTree(act)
        def sharp(o):
            r_,t_=turns(o[0]*g,g,1.0); m_=tr_.query(r_)[0]<=r1*SP; return float(t_[m_].max()) if m_.any() else 0.0
        s0_=sharp(out[k_])
        if s0_>LIGHTTURN:
            later=[i for i in range(k_+1,len(out)) if good(Q_[i])]; sh=[sharp(out[i]) for i in later]
            ok_=[i for i,v in zip(later,sh) if v<=LIGHTTURN]
            k2=ok_[0] if ok_ else (later[int(np.argmin(sh))] if later and min(sh)<s0_-15 else k_)
            if k2!=k_: A.say('   light tidying goes on from state %d to %d: sharpest turn near the arc (within 1 SP) %.0f -> %.0f degrees, curve moved %.1f -> %.1f SP'%(k_,k2,s0_,sharp(out[k2]),way[k_],way[k2])); k_=k2; cap=1e9
    if k_<len(out)-1:
        A.say('   %stidying stopped at state %d of %d: %s'%('light ' if lt else '',k_,len(out)-1,'after it the curve has moved far enough (%.1f SP; %.1f at the end)'%(way[k_],way[-1]) if good(Q_[-1]) else ('after it the curve gets a spike (sharpest turn within 1 SP %.0f -> %.0f degrees)'%(sp_[0],sp_[-1]) if sp_[-1]>smax else 'after it the strands come too close (distance %.1f -> %.1f SP)'%(Q_[0]['dss'],Q_[-1]['dss']))))
        out=out[:k_+1]
        if k_>0:                                                    # (the part that stays is put back on the curve at the start, as at the end of a full tidying)
            c0=TG.dg(*out[0])[1]; f_=TG.finish(out[-1][0],out[-1][1],out[0][0],wf,c0,TG.dg(*out[0])[0]['n'])
            qf=qn(f_); qf['spike']=float(turns(np.vstack([f_[0],f_[0][:4]])*g,g,1.0)[1].max())
            if good(qf): out[-1]=f_
    qa,qb=quality(out[0][0]*g,out[0][1],SP*g),quality(out[-1][0]*g,out[-1][1],SP*g)                 # the whole picture must not get worse either
    if len(out)>1 and (qb['dss']<0.9*min(qa['dss'],2.0) or qb['dcc']<0.9*min(qa['dcc'],2.5)):
        A.say('   tidying left out: far from its place the picture would get worse (strands %.1f -> %.1f SP, crossings %.1f -> %.1f SP)'%(qa['dss'],qb['dss'],qa['dcc'],qb['dcc'])); out=out[:1]
    s2,info=smooth_all(out[-1]); A.say('   '+info)              # with the tidying, the wiggles of the other strands are taken out too
    if s2 is not out[-1]: out.append(s2)
    return out,Ls
_gstates=T.states; BUD=[]
GLOB=lambda: G[0]<env('GLOBALG','2')      # the picture is still the closure of the braid (not yet tightened once): the whole curve is tightened, as before
def budget_states(Pn,z,act=None):
    """the tightening of the whole curve, stopped early: the slack near the change goes first, the slow rearrangement of the whole diagram
    is left out.  It is stopped when 95 % of the curve has moved by more than BUD95, or some point by more than BUDMAX (in SP)"""
    out,Ls=_gstates(Pn,z); t0=cKDTree(out[0][0]); b95,bmax=env('BUD95','1.2'),env('BUDMAX','5'); K=len(out)-1; prof=[]
    for k_ in range(1,len(out)):
        d=np.maximum(t0.query(out[k_][0])[0],0)/SP; prof.append((np.percentile(d,95),d.max()))
        if (prof[-1][0]>b95 or prof[-1][1]>bmax) and k_>=3: K=k_-1; break
    d=t0.query(out[-1][0])[0]/SP; BUD.append((K,len(out)-1,prof[K-1][0],prof[K-1][1],np.percentile(d,95),d.max()))
    A.say('   budget: state %d of %d; moved (95%%, largest) %.1f, %.1f SP; the full tightening would move %.1f, %.1f SP'%BUD[-1])
    return out[:K+1],Ls[:K+1]
MODE_=os.environ.get('TIDY','budget')
if MODE_=='budget': local_states=budget_states; T.states=lambda Pn,z: budget_states(Pn,z)
else: T.states=lambda Pn,z: _gstates(Pn,z) if GLOB() else local_states(Pn,z,ACTIVE[0])
_turn=T.turn_; T.turn_=lambda p,q: _turn(p,q) if G[0]<env('GLOBALG','2') and not NOTURN[0] else q      # (the first tightening of the whole curve may turn the picture, as before; a local tidying may not)
_say=A.say; A.MUTE=False
def say(*a,**k):
    if not A.MUTE: _say(*a,**k)
A.say=say
# ---- the view
Cam=A.R.Camera; VIEW=dict(mode='fit'); VLOG=[]
def fit(cam,P_):
    m=MARG*SP*G[0]; c,s=cam.target(P_.min(0)-m,P_.max(0)+m); return np.array(c,float),float(s)
def inside(cam,c,s,P_,pad):
    x0,y0,x1,y1=cam.area; Q=np.abs((P_-c)*s); return Q[:,0].max()<=(x1-x0)/2-pad and Q[:,1].max()<=(y1-y0)/2-pad
def update(self,P,smooth=0.25,focus=None,fw=0.0):
    if self.c is None or VIEW['mode']=='fit': self.c,self.s=fit(self,P); VIEW['mode']='hold'
    if VIEW.get('check') is not None:
        pts=VIEW.pop('check')
        if not inside(self,self.c,self.s,pts,10): VIEW.update(mode='auto',a=(np.array(self.c,float),self.s),b=fit(self,np.vstack([P,pts])),k=0,n=18); VLOG.append('arc')
    if VIEW['mode']=='auto':
        VIEW['k']+=1; VIEW['t']=A.ease(min(1.0,VIEW['k']/VIEW['n']))
    if VIEW['mode'] in ('move','auto'):
        t=VIEW['t']; (c0,s0),(c1,s1)=VIEW['a'],VIEW['b']; self.c=c0+(c1-c0)*t; self.s=s0*(s1/s0)**t
        if VIEW['mode']=='auto' and VIEW['k']>=VIEW['n']: VIEW['mode']='hold'
Cam.update=update
# ---- the arc: longer ends, a smooth route
DCC,DXX,RXX=env('DCC','2.8'),env('DXX','2.0'),env('RXX','2.6')
ARCSM,ARCCAP,RHARD,ARCWAV,ARCQ=env('ARCSM','5'),env('ARCCAP','1.2'),env('RHARD','1.8'),env('ARCWAV','25'),env('ARCQ','0.58'); SMOO=[]
def relax(arc,rest,zrest,lifted,Aft,g,ten,stf,rounds,floor,hfun=None,rec=None):
    """the arc under tension and stiffness, kept away from the strands that it does not cross; the rest is fixed.  A round is taken only if
    the diagram is the same and the room does not fall below the floor.  Returns (arc, quality, newP, newz, zclean), rounds, first quality"""
    import fastgeom
    h=0.5*SP*g; rs=lambda a_: resample_open(a_,max(8,int(ln(a_)/h)+1)); fx=2; c_=1.2*SP*g
    def build(a_): return np.vstack([a_[:-1],rest[:-1]]),np.r_[(lifted(len(a_)) if hfun is None else hfun(a_))[:-1],zrest[:-1]]   # hfun: heights that depend on where the arc crosses
    def score(a_):
        nP,nz=build(a_); e_=extract(nP,nz)
        if not A.iso_ex(e_,Aft): return None
        zc=M.zprofile(nP,e_['passes'],e_['total']); q_=quality(nP,zc,SP*g,ex=e_,near=a_); KEEP.append((q_['dcc'],q_['dx'])); return q_['score'],nP,nz,zc
    KEEP=[]
    s0=score(arc)
    if s0 is None: return None,0,None
    k0=KEEP[-1]; near_ok=lambda: KEEP[-1][0]>=min(k0[0],DCC)-1e-9 and KEEP[-1][1]>=min(k0[1],DXX)-1e-9   # distances between crossings, and from a crossing to another strand, in SP
    Ir,Tr,Jr,Ur=fastgeom.intersections(rest); kx=(Ir<len(rest)-1)&(Jr<len(rest)-1); XR=rest[Ir[kx]]+Tr[kx][:,None]*(rest[Ir[kx]+1]-rest[Ir[kx]]) if kx.any() else np.zeros((0,2))
    xtree=cKDTree(XR) if len(XR) else None; rx=RXX*SP*g           # the arc keeps this distance from the crossings of the other strands, so no new crossing lies next to an old one
    kr=cum(rest); ob=rest[(kr>2.2*c_)&(kr<kr[-1]-2.2*c_)]; ob=resample_open(ob,max(8,int(ln(ob)/(0.2*SP*g)))); best=(arc,)+s0; nb=0; fl=min(s0[0],floor)-0.05
    step=1.0
    for b in range(rounds):
        a_=best[0].copy(); m=len(a_)-1; tmp=[]
        for it in range(25 if hfun is None else 10):
            if it%5==0:            # (a crossing that slides: the places where the arc may touch a strand are found again)
                Pc=np.vstack([a_[:-1],rest[:-1]]); I,T_,J,U=fastgeom.intersections(Pc); k_=(I<m)&(J>=m); Xc=Pc[I[k_]]+T_[k_][:,None]*(Pc[I[k_]+1]-Pc[I[k_]]) if k_.any() else np.zeros((0,2))
                free=np.ones(len(ob),bool) if not len(Xc) else cKDTree(Xc).query(ob)[0]>1.6*c_; tree=cKDTree(ob[free]) if free.any() else None; obf=ob[free]
                if rec is not None and it: tmp.append(a_.copy())
            L_=np.zeros_like(a_); L_[1:-1]=(a_[:-2]+a_[2:])/2-a_[1:-1]; L2=np.zeros_like(a_); L2[1:-1]=(L_[:-2]+L_[2:])/2-L_[1:-1]; V_=ten*L_[fx:-fx]-stf*L2[fx:-fx]
            V_*=np.minimum(1,0.2*c_/np.maximum(np.linalg.norm(V_,axis=1),1e-12))[:,None]; w=a_[fx:-fx]; w+=step*V_
            if tree is not None:
                d,i_=tree.query(w); bad=d<c_
                if len(Xc): bad&=cKDTree(Xc).query(w)[0]>1.6*c_
                if bad.any(): v=w[bad]-obf[i_[bad]]; w[bad]=obf[i_[bad]]+v/np.maximum(d[bad],1e-12)[:,None]*c_
            if xtree is not None:
                sa_=cum(a_)[fx:-fx]; rxe=np.minimum(rx,0.8*np.minimum(sa_,sa_[-1]+sa_[0]-sa_))    # (less near the ends of the arc, which lie next to a crossing of their own strand)
                dx_,ix_=xtree.query(w); bx=dx_<rxe
                if bx.any(): v=w[bx]-XR[ix_[bx]]; w[bx]=w[bx]+0.5*(rxe[bx]-dx_[bx])[:,None]*v/np.maximum(dx_[bx],1e-12)[:,None]
        e0,e1=a_[:fx].copy(),a_[-fx:].copy(); a_=rs(a_); a_[:fx]=e0; a_[-fx:]=e1; s1=score(a_)
        if s1 is None or s1[0]<min(best[1],floor)-0.05:           # never worse than it is, and not below the floor once it is above it
            if step<0.2: break
            step*=0.5; continue                                     # (with a sliding crossing: the same round again with smaller steps)
        done=np.linalg.norm(resample_open(a_,60)-resample_open(best[0],60),axis=1).max()<0.02*SP*g; best=(a_,)+s1; nb+=1
        if rec is not None: rec.extend(tmp+[a_.copy()])
        if done: break
    if hfun is None and ARCSM>0:                                  # the ripples of the arc are taken out (it had followed the middle between the crossings, which is a zigzag line)
        from scipy.ndimage import gaussian_filter1d
        a0=best[0]; m=len(a0)-1; sa=cum(a0); Lr=sa[-1]; e_=np.minimum(sa,Lr-sa); we=np.clip(e_/(2.0*SP*g),0,1); we=(we*we*(3-2*we))[:,None]; rh=np.minimum(RHARD*SP*g,0.8*e_); capd=ARCCAP*SP*g
        def wavy(q_):
            q=resample_open(q_,max(8,int(ln(q_)/(SP*g))+1)); t=np.diff(q,axis=0); th=np.arctan2(t[:-1,0]*t[1:,1]-t[:-1,1]*t[1:,0],(t[:-1]*t[1:]).sum(1)); return float(np.degrees(np.abs(th).sum()-abs(th.sum())))
        w0=wavy(a0)
        if w0>ARCWAV and len(a0)>2*fx+6:
            Pc=np.vstack([a0[:-1],rest[:-1]]); I,T_,J,U=fastgeom.intersections(Pc); k_=(I<m)&(J>=m); Xc=Pc[I[k_]]+T_[k_][:,None]*(Pc[I[k_]+1]-Pc[I[k_]]) if k_.any() else np.zeros((0,2))
            free=np.ones(len(ob),bool) if not len(Xc) else cKDTree(Xc).query(ob)[0]>1.6*c_; obf=ob[free]; tree=cKDTree(obf) if free.any() else None; xct=cKDTree(Xc) if len(Xc) else None
            for sg,K in ((ARCSM,4),(ARCSM,2),(0.6*ARCSM,2),(0.6*ARCSM,1)):
                b_=a0.copy()
                for it in range(K):
                    b_=b_+we*(gaussian_filter1d(b_,sg,axis=0,mode='nearest')-b_); dv=b_-a0; mm=np.linalg.norm(dv,axis=1); b_=a0+dv*np.minimum(1,capd/np.maximum(mm,1e-12))[:,None]
                    if tree is not None:
                        d,i_=tree.query(b_); bad=d<c_
                        if xct is not None: bad&=xct.query(b_)[0]>1.6*c_
                        if bad.any(): v=b_[bad]-obf[i_[bad]]; b_[bad]=obf[i_[bad]]+v/np.maximum(d[bad],1e-12)[:,None]*c_
                    if xtree is not None:
                        dx_,ix_=xtree.query(b_); bx=dx_<rh
                        if bx.any(): v=b_[bx]-XR[ix_[bx]]; b_[bx]=XR[ix_[bx]]+v/np.maximum(dx_[bx],1e-12)[:,None]*rh[bx][:,None]
                    b_[:fx]=a0[:fx]; b_[-fx:]=a0[-fx:]
                s1=score(b_); w1=wavy(b_)
                if s1 is not None and s1[0]>=min(best[1],ARCQ)-0.03 and w1<w0-5:      # (the arc may come closer to a crossing than RXX, but not closer than RHARD)
                    SMOO.append((w0,w1,sg/2,K,best[1],s1[0])); best=(b_,)+s1; break
            else: SMOO.append((w0,w0,0,0,best[1],best[1]))
    return best,nb,s0[0]
def shape(pl,P,z,Aft):
    g=pl['G']; old,route,rest,zrest,zold=pl['old'],pl['route'],pl['rest'],pl['zrest'],pl['zold']; typ=pl['plan']['typ']; lifted=lambda n: A.lifted_heights(n,0,None,typ)
    assert len(zrest)==len(rest) and len(zold)==len(old),'heights'
    ex=extract(P,z); ps=sorted(p[0] for p in ex['passes']); tot=ex['total']; S_=cumlen(P)[0]
    def room(pt,back):
        s_=S_[int(np.argmin(np.linalg.norm(P-pt,axis=1)))]; d=[((s_-x) if back else (x-s_))%tot for x in ps]; return min(d) if d else tot
    Sr=cum(rest); E=EXT*SP*g; lim=lambda r_: min(E,r_-1.3*SP*g); ka=0; ra=room(old[0],True); kb=0; rb=room(old[-1],False)
    while ka<len(rest)-12 and Sr[-1]-Sr[-2-ka]<lim(ra): ka+=1                                  # the ends of the arc may go back as far as the next crossing allows
    while kb<len(rest)-12-ka and Sr[kb+1]<lim(rb): kb+=1
    if ka: add=rest[-1-ka:-1]; old=np.vstack([add,old]); route=np.vstack([add,route]); zold=np.r_[zrest[-1-ka:-1],zold]; rest=rest[:len(rest)-ka]; zrest=zrest[:len(zrest)-ka]
    if kb: add=rest[1:kb+1]; old=np.vstack([old,add]); route=np.vstack([route,add]); zold=np.r_[zold,zrest[1:kb+1]]; rest=rest[kb:]; zrest=zrest[kb:]
    del SMOO[:]
    arc0=resample_open(route,max(8,int(ln(route)/(0.5*SP*g))+1)); best,nb,s0=relax(arc0,rest,zrest,lifted,Aft,g,0.35,0.15,int(env('TAUT','48')),0.8)
    assert best is not None,'the route with longer ends is another diagram'
    arc,q1,newP,newz,zc=best; SHAPE.append((ka,kb,nb,ln(route)/g/SP,ln(arc)/g/SP))
    A.say('   shape: ends longer by %.1f and %.1f SP, %d rounds, route %.0f -> %.0f SP, quality %.2f -> %.2f'%((Sr[-1]-Sr[-1-ka])/g/SP,Sr[kb]/g/SP,nb,ln(route)/g/SP,ln(arc)/g/SP,s0,q1))
    if SMOO: A.say('   shape: ripples of the arc (turning that cancels) %.0f -> %.0f degrees (width %.1f SP, %d times), quality %.2f -> %.2f'%SMOO[-1])
    pl.update(old=old,route=arc,rest=rest,zrest=zrest,zold=zold,newP=newP,newz=newz,zclean=zc); return pl
_pt=T.plan_taut
WIDE=int(env('WIDE','3')); WIDETOL=env('WIDETOL','2'); WIDER=[]; PLN=[0]
def wider(P,z,B,kind,hl):
    """the crossings next to the arc on its strand, outwards on both sides, at which the strand passes in the same way as on the arc
    (all over or all under): the arc may be taken longer by them, and it is still one arc that passes over (under) everything"""
    from move2 import isomorphism
    ex=extract(P,z); nB,adjB,labB=B; g_=isomorphism((nB,adjB),(ex['n'],ex['adj'])); assert g_ is not None,'not the diagram'
    lab2G={labB[c]:g_((c,0))[0] for c in range(nB)}; G2lab={v:k for k,v in lab2G.items()}; ps=ex['passes']; m=len(ps); pidx={(p[1],p[2]):k for k,p in enumerate(ps)}
    typ='over' if kind=='PU-over' else 'under'; arc=[pidx[(lab2G[l],typ)] for l in hl]; run=None
    for st in arc:
        ks=[(st+t)%m for t in range(len(arc))]
        if set(ks)==set(arc): run=ks; break
    assert run is not None,'arc passes are not contiguous'
    used={ps[k][1] for k in run}; out=[]
    for step,k in ((-1,(run[0]-1)%m),(1,(run[-1]+1)%m)):
        lst=[]
        while ps[k][2]==typ and ps[k][1] not in used and len(lst)<WIDE and len(used)<ex['n']-1: lst.append(G2lab[ps[k][1]]); used.add(ps[k][1]); k=(k+step)%m
        out.append(lst)
    return out
def widen(pl,Aft,ka,kb):
    """the arc as it is laid down, taken longer by ka crossings before its start and kb after its end, where its strand passes in the
    same way as on the arc; the longer piece is then pulled taut with its new ends fixed, so the old ends of the arc are no corners any
    more.  Returns a dict (the changed entries of the plan, cost, ...) or a string that says why not"""
    g=pl['G']; route,rest,zrest,old,zold=pl['route'],pl['rest'],np.asarray(pl['zrest'],float),pl['old'],np.asarray(pl['zold'],float); typ=pl['plan']['typ']
    if len(zrest)!=len(rest) or len(zold)!=len(old): return 'heights'
    ex=extract(pl['newP'],pl['zclean']); tot=ex['total']; La=ln(route); Lr=ln(rest); ps=sorted(ex['passes'],key=lambda p_:p_[0]); where={}
    for p_ in ps: where.setdefault(p_[1],[]).append(p_[0])
    rp=[p_ for p_ in ps if p_[0]>La+1e-9]; ea=eb=0.0; cap=env('EXT','30')*SP*g
    if len(rp)<ka+kb+3: return 'too few crossings'
    if kb:
        if any(rp[i][2]!=typ for i in range(kb)): return 'the strand passes the other way there'
        gap=rp[kb][0]-rp[kb-1][0]
        if gap<2.6*SP*g: return 'no room after the last crossing'
        eb=(rp[kb-1][0]-La)+min(gap-1.3*SP*g,cap)
    if ka:
        if any(rp[-1-i][2]!=typ for i in range(ka)): return 'the strand passes the other way there'
        gap=rp[-ka][0]-rp[-ka-1][0]
        if gap<2.6*SP*g: return 'no room before the first crossing'
        ea=(tot-rp[-ka][0])+min(gap-1.3*SP*g,cap)
    for p_ in rp[:kb]+(rp[-ka:] if ka else []):
        if sum(La+eb<s_<tot-ea for s_ in where[p_[1]])!=1: return 'a crossing of the longer piece with itself'
    Ca,zCa=cutline(rest,zrest,Lr-ea,Lr) if ea else (route[:1],zrest[-1:]); Cb,zCb=cutline(rest,zrest,0,eb) if eb else (route[-1:],zrest[:1]); restn,zrestn=cutline(rest,zrest,eb,Lr-ea)
    W0=np.vstack([Ca[:-1],route,Cb[1:]]); Wo=np.vstack([Ca[:-1],old,Cb[1:]]); zWo=np.r_[zCa[:-1],zold,zCb[1:]]; lifted=lambda n: A.lifted_heights(n,0,None,typ)
    best,nb,q0=relax(resample_open(W0,max(8,int(ln(W0)/(0.5*SP*g))+1)),restn,zrestn,lifted,Aft,g,0.35,0.15,int(env('TAUT','48')),env('WFLOOR','0.8'))
    if best is None: return 'the longer arc is another diagram'
    Wn,q1,Pc,newz,zc=best; Lt=ln(np.vstack([Pc,Pc[:1]]))/g/SP; tn=turns(Wn,g,2.5)[1].max()
    return dict(cost=Lt+0.15*max(0.0,tn-90),Lt=Lt,tn=tn,q=q1,nb=nb,lift=ln(Wo)/g/SP,laid=ln(Wn)/g/SP,upd=dict(old=Wo,zold=zWo,route=Wn,rest=restn,zrest=zrestn,newP=Pc,newz=newz,zclean=zc,q=quality(Pc,zc,SP*g,near=Wn)))
# ---- PRES: a file with the pictures before and after every arc move of this part (of union.py: they differ only in the arcs, and
#      every arc has room in each of them).  Then an arc is not planned: it is laid as the next picture has it
PRES=pickle.load(open(os.environ['PRES'],'rb')) if os.environ.get('PRES') else None; PIDX={}; PLOG=[]
def _cen(Pk):
    Q=np.vstack([Pk,Pk[:1]]); d=np.linalg.norm(np.diff(Q,axis=0),axis=1); return float(d.sum()),((Q[:-1]+Q[1:])/2*d[:,None]).sum(0)/d.sum()
def prescribed(P,z,B,Aft,kind,hl):
    import bclib as BC
    pics=PRES['pics']; r_=len(pics)-1; k=PIDX.setdefault(id(hl),len(PIDX)); g=G[0]
    if k>=r_ or kind not in ('PU-over','PU-under'): return None
    cur,tgt=pics[r_-k][0],pics[r_-k-1][0]; (l0,m0),(l1,m1)=_cen(cur),_cen(P); a=l1/l0; b=m1-a*m0; dn=lambda S_: cKDTree(BC.dense(S_,12))
    for it in range(12):                                             # (the picture is the stored one up to its place and size)
        d_,i_=dn(P).query(a*cur+b); m_=d_<=np.percentile(d_,90); x=cur[m_]; y=BC.dense(P,12)[i_[m_]]; xm,ym=x.mean(0),y.mean(0); a=float(((x-xm)*(y-ym)).sum()/((x-xm)**2).sum()); b=ym-a*xm
    e_=dn(P).query(a*cur+b)[0]/(SP*g)
    if np.percentile(e_,95)>0.3: A.say('   prescribed arc %d: the picture is not the stored one (95 %% of its points within %.2f SP)'%(k+1,np.percentile(e_,95))); return None
    Tg=a*tgt+b; par,_=BC.locate(Tg,P,0.12*SP*g,True,4); on=~np.isnan(par); n=len(P)
    if on.all() or not on.any(): A.say('   prescribed arc %d: no arc found'%(k+1)); return None
    s0=int(np.argmax(on)); idx=(s0+np.arange(n))%n; f=on[idx]; runs=[]; i=0                    # the runs of points that are not on the next picture
    while i<n:
        if f[i]: i+=1; continue
        j=i
        while j<n and not f[j]: j+=1
        runs.append((i,j)); i=j
    runs.sort(key=lambda t:t[0]-t[1]); i0,j0=runs[0]; other=sum(j-i for i,j in runs[1:])
    ia=idx[i0-1]; ib=idx[j0%n] if j0<n else idx[0]
    # the arc begins a little before the place where the two pictures part (PRESEXT SP, not past a crossing): there both courses are the same,
    # so the arc leaves the rest of the curve in its direction all the time (else it turns about the first point that is off the next picture)
    EXT_=env('PRESEXT','1.0')*SP*g
    if EXT_>0:
        Sx=cumlen(P)[0]; tx=Sx[-1]; px=np.array([p_[0] for p_ in extract(P,z)['passes']]); mg=env('PRESGAP','1.2')*SP*g      # (the coloured arc must not seem to end at a crossing)
        def _ext(i_,sg_):
            j_=i_; way_=0.0
            while way_<EXT_:
                k_=(j_+sg_)%n
                if not on[k_] or k_ in (ia,ib): break
                a_,b_=(Sx[k_],Sx[j_]) if sg_<0 else (Sx[j_],Sx[k_]); ln_=(b_-a_)%tx
                if len(px) and (((px-a_+mg)%tx)<=ln_+2*mg).any(): break
                way_+=ln_; j_=k_
            return j_
        ia,ib=_ext(ia,-1),_ext(ib,1)
    old_i=(ia+np.arange((ib-ia)%n+1))%n; rest_i=(ib+np.arange((ia-ib)%n+1))%n
    old=P[old_i]; zold=np.asarray(z,float)[old_i]; rest=P[rest_i]; zrest=np.asarray(z,float)[rest_i]; m=len(Tg)
    nx_=(ib+1)%n; dp_=(par[nx_]-par[ib]) if on[nx_] else (par[ib]-par[(ib-1)%n]); sg=1.0 if ((dp_+m/2)%m-m/2)>0 else -1.0     # the direction in which the picture runs along the next one (read at the end of the arc, which may lie beyond the run)
    u0,u1=par[ia],par[ib]; span=((u1-u0)*sg)%m; ks=[]; q_=np.floor(u0)+1 if sg>0 else np.ceil(u0)-1
    while ((q_-u0)*sg)%m<span-1e-9 and len(ks)<=m: ks.append(int(q_)%m); q_+=sg
    route=np.vstack([P[ia][None],Tg[ks],P[ib][None]]) if ks else np.vstack([P[ia][None],P[ib][None]])
    typ='over' if kind=='PU-over' else 'under'; lifted=lambda nn: A.lifted_heights(nn,0,None,typ)
    ex=extract(P,z); S_=cumlen(P)[0]; lo,hi=S_[ia],S_[ib]; ins=lambda s_: (lo<s_<hi) if lo<hi else (s_>lo or s_<hi); bad=[p_ for p_ in ex['passes'] if ins(p_[0]) and p_[2]!=typ]
    if bad: A.say('   prescribed arc %d: the piece that differs passes %d crossings the other way'%(k+1,len(bad))); return None
    arc=resample_open(route,max(8,int(ln(route)/(0.5*SP*g))+1)); newP=np.vstack([arc[:-1],rest[:-1]]); newz=np.r_[lifted(len(arc))[:-1],zrest[:-1]]; exn=extract(newP,newz)
    if not A.iso_ex(exn,Aft): A.say('   prescribed arc %d: the next picture is another diagram here'%(k+1)); return None
    zc=M.zprofile(newP,exn['passes'],exn['total']); q=quality(newP,zc,SP*g,ex=exn,near=arc)
    PLOG.append((k+1,ln(old)/g/SP,ln(arc)/g/SP,q['score'],other)); A.say('   prescribed arc %d: lifted %.0f SP, laid %.0f SP as in the next picture, quality %.2f (%d other points off the next picture)'%PLOG[-1])
    return dict(old=old,zold=zold,route=arc,rest=rest,zrest=zrest,newP=newP,newz=newz,zclean=zc,q=q,plan=dict(typ=typ),G=g,fixed=True)
PEND=[]
def pres_end(P,z,g,act=None):
    """PRES: after the last prescribed arc, the tidying before the 4-move ends at the tidy picture of the reference run (the stored
    picture before it was spread), so that the next part starts from the same picture as in the reference run.  States, or None"""
    if PRES is None or PEND or NEXT[0] is not None or not int(env('PRESEND','1')) or 'pics_before' not in PRES or len(PLOG)<len(PRES['pics'])-1: return None
    import bclib as BC, guided as GD
    cur=PRES['pics'][0][0]; (l0,m0),(l1,m1)=_cen(cur),_cen(P); a=l1/l0; b=m1-a*m0; DP=BC.dense(P,12); dn=cKDTree(DP)
    for it in range(12):
        d_,i_=dn.query(a*cur+b); m_=d_<=np.percentile(d_,90); x=cur[m_]; y=DP[i_[m_]]; xm,ym=x.mean(0),y.mean(0); a=float(((x-xm)*(y-ym)).sum()/((x-xm)**2).sum()); b=ym-a*xm
    e_=dn.query(a*cur+b)[0]/(SP*g)
    if np.percentile(e_,95)>0.3: A.say('   tidy picture of the reference run: the picture is not the stored one (95 %% of its points within %.2f SP)'%np.percentile(e_,95)); return None
    Xe,ze=PRES['pics_before'][0]; tgt=((a*np.asarray(Xe,float)+b)/g,np.asarray(ze,float)); s0=first(P/g,z); c0=W.dg(*s0)[1]
    if W.dg(*tgt)[1]!=c0: A.say('   tidy picture of the reference run: another diagram'); return None
    if None not in W.way([s0,tgt],c0): PEND.append('straight'); A.say('   the tidying ends at the tidy picture of the reference run (reached straight)'); return [s0,tgt]
    if os.environ.get('PENDDUMP'): pickle.dump((s0,tgt,c0,g),open(os.environ['PENDDUMP'],'wb'))
    if os.environ.get('PENDWAY'):                                   # a way made beforehand (pend_way.py): its states
        way=pickle.load(open(os.environ['PENDWAY'],'rb'))
        if W.dg(*way[0])[1]==c0 and np.abs(way[0][0].mean(0)-s0[0].mean(0)).max()<0.05*SP and None not in W.way([s0,way[0]],c0) and None not in W.way(list(way),c0):
            PEND.append('file'); A.say('   the tidying ends at the tidy picture of the reference run (way of the file, %d states)'%len(way)); return [s0]+list(way)
        A.say('   the way of the file does not fit here')
    if int(env('PENDLOCAL','1')) and act is not None:                # not straight: the usual tidying first (the tidy picture of the reference run was made by it), and from its result to that picture
        try:
            loc,_=local_states(P/g,z,act); s1=loc[-1]
            if W.dg(*s1)[1]==c0:
                pc=W.way([s1,tgt],c0); rm=lambda o: quality(o[0]*g,o[1],SP*g)['dss']
                if None not in pc and int(env('PENDEARLY','1')):      # the earliest state of the tidying from which that picture is reached straight with room: the tidying does not go further than needed and then back
                    for j_ in range(1,len(loc)):
                        pj=W.way([loc[j_],tgt],c0)
                        if None in pj: continue
                        mids=[((1-t_)*p_[0]+t_*p_[1],p_[2]) for p_ in pj for t_ in (0.25,0.5,0.75)]
                        if min(rm(o) for o in mids)>=min(1.0,rm(loc[0]),rm(tgt))-1e-6: loc=loc[:j_+1]; s1=loc[-1]; A.say('   (the usual tidying is left after %d of its states: from there the tidy picture is reached straight with room)'%(j_+1)); break
                if None not in pc: PEND.append('local'); A.say('   the tidying ends at the tidy picture of the reference run (the usual tidying, %d states, then straight; strands at least %.2f SP apart)'%(len(loc),min(rm(o) for o in loc))); return list(loc)+[tgt]
                g2=GD.guided(s1,tgt,c0,N=int(env('BACKSTEPS','24')),sig=env('BACKSIG','3'),say=A.say,tidy=(0.44,0.06,0,env('REP','2.7'),0.5),amin=40.0)
                if g2 is not None and min(rm(o) for o in g2[0])>=0.6: PEND.append('local+steps'); A.say('   the tidying ends at the tidy picture of the reference run (the usual tidying, then %d small steps; strands at least %.2f SP apart)'%(len(g2[0])-1,min(rm(o) for o in list(loc)+list(g2[0])))); return list(loc)+list(g2[0][1:])
                A.say('   from the usual tidying, the tidy picture of the reference run is not reached with room')
        except AssertionError as e: A.say('   the usual tidying before the tidy picture of the reference run: '+repr(e))
    gd=GD.guided(s0,tgt,c0,N=int(env('BACKSTEPS','24')),sig=env('BACKSIG','3'),say=A.say,tidy=(0.44,0.06,0,env('REP','2.7'),0.5),amin=40.0)
    if gd is None: A.say('   tidy picture of the reference run: no way, the usual tidying instead'); return None
    PEND.append('steps'); A.say('   the tidying ends at the tidy picture of the reference run (%d small steps)'%(len(gd[0])-1)); return list(gd[0])
def plan_local(P,z,B,Aft,kind,hl):
    if T.MODE[0]=='R2' or GLOB(): return _pt(P,z,B,Aft,kind,hl)
    if PRES is not None:
        try: pl=prescribed(P,z,B,Aft,kind,hl)
        except AssertionError as e: A.say('   prescribed arc: '+repr(e)); pl=None
        if pl is not None: WIDER.append((0,0)); return pl
    g=G[0]
    if os.environ.get('DUMP'): PLN[0]+=1; pickle.dump((P,z,B,Aft,kind,hl,g),open(os.path.join(sys.argv[1],'plan_%02d.pkl'%PLN[0]),'wb'))
    pl=T._pe2(P,z,B,Aft,kind,hl)
    if pl is None: return None
    pl['G']=g
    try: pl=shape(pl,P,z,Aft)
    except AssertionError as e: A.say('   shape left out: '+repr(e)); WIDER.append((0,0)); return pl
    if not (WIDE and kind in ('PU-over','PU-under') and Aft[0]): WIDER.append((0,0)); return pl
    Lt0=ln(np.vstack([pl['newP'],pl['newP'][:1]]))/g/SP; tn0=turns(pl['route'],g,2.5)[1].max(); c0=Lt0+0.15*max(0.0,tn0-90); q0=pl['q']['score']; took=(0,0); said=False
    for ka,kb in sorted(((a,b) for a in range(WIDE+1) for b in range(WIDE+1) if a+b),key=lambda t:(-(t[0]+t[1]),t)):   # the longest arc that is not worse
        r=widen(pl,Aft,ka,kb)
        if isinstance(r,str): continue
        if not said: A.say('   longer arc: as planned, lifted %.0f SP, laid %.0f SP, whole curve %.0f SP, sharpest turn %.0f degrees, quality %.2f'%(ln(pl['old'])/g/SP,ln(pl['route'])/g/SP,Lt0,tn0,q0)); said=True
        ok=r['q']>=min(0.7,q0)-0.05 and r['cost']<=c0+WIDETOL
        A.say('   longer arc %d+%d: lifted %.0f SP, laid %.0f SP, whole curve %.0f SP, sharpest turn %.0f degrees, quality %.2f, %d rounds%s'%(ka,kb,r['lift'],r['laid'],r['Lt'],r['tn'],r['q'],r['nb'],'   <- taken' if ok else ''))
        if ok: pl.update(r['upd']); took=(ka,kb); break
    WIDER.append(took); return pl
A.plan_elem=plan_local
_settle=T.settle
def round_route(pl,Aft):
    """GLOB (the first arc of part 3, planned on the picture of the braid): the laid arc leaves the rest of the curve in its direction at
    both ends.  Near an end, a piece of the arc (1 to 7 SP) is laid again as arcs of the largest circle that fits and a straight piece;
    the arc may begin up to 6 SP earlier on the rest of the curve (not nearer than 1.3 SP to its next crossing), so that the circle can
    be large.  The picture after the move must be the same diagram, with a quality that is not much worse"""
    try:
        import dub
        if pl.get('hug') or pl.get('fixed') or not int(env('ROUNDGLOB','1')): return pl
        g=pl.get('G',G[0]); u=SP*g; typ=pl['plan']['typ']; un_=lambda v: v/max(1e-12,np.linalg.norm(v))
        rest0=np.asarray(pl['rest'],float); zrest0=np.asarray(pl['zrest'],float); old0=np.asarray(pl['old'],float); zold0=np.asarray(pl['zold'],float); Lr=cum(rest0)[-1]
        def build(arc,e0,e1):
            """the arc from the point of the rest e0 before its old beginning to the point e1 after its old end"""
            rest,zrest=cutline(rest0,zrest0,e1,Lr-e0) if (e0>0 or e1>0) else (rest0,zrest0)
            arc=resample_open(arc,max(8,int(ln(arc)/(0.5*u))+1)); newP=np.vstack([arc[:-1],rest[:-1]]); newz=np.r_[A.lifted_heights(len(arc),0,None,typ)[:-1],zrest[:-1]]; exn=extract(newP,newz)
            if not A.iso_ex(exn,Aft): return None
            zc=M.zprofile(newP,exn['passes'],exn['total']); return arc,newP,newz,zc,quality(newP,zc,u,ex=exn,near=arc),rest,zrest
        def mturn(Q,w=0.5*u):
            S=cum(Q); x=np.arange(w,S[-1]-w,0.1*u)
            if len(x)==0: return 0.0
            f=lambda y: np.stack([np.interp(y,S,Q[:,0]),np.interp(y,S,Q[:,1])],-1); v1=f(x)-f(x-w); v2=f(x+w)-f(x)
            return float(np.degrees(np.arccos(np.clip((v1*v2).sum(1)/np.maximum(1e-12,np.linalg.norm(v1,axis=1)*np.linalg.norm(v2,axis=1)),-1,1))).max())
        route=np.asarray(pl['route'],float); cur=build(route,0.0,0.0)
        if cur is None: return pl
        q0=cur[4]['score']; ex0=extract(cur[1],cur[3]); La0=ln(cur[0]); ps=np.array([p_[0] for p_ in ex0['passes']]); onr=ps[ps>La0+1e-9]
        gap=[(ex0['total']-onr.max()) if len(onr) else 1e9,(onr.min()-La0) if len(onr) else 1e9]; E=[0.0,0.0]       # from the two ends of the arc to the next crossing of the rest
        Sr=cum(rest0); fr=lambda y: np.array([np.interp(y,Sr,rest0[:,0]),np.interp(y,Sr,rest0[:,1])])
        for end in (0,1):
            R_=route if end==0 else route[::-1]; S=cum(R_); f=lambda y: np.array([np.interp(y,S,R_[:,0]),np.interp(y,S,R_[:,1])])
            back=(lambda y: fr(Lr-y)) if end==0 else (lambda y: fr(y))            # the point of the rest y before this end (E of the other end is not changed here)
            pre=np.array([back(y) for y in np.arange(1.5*u+0.0,-1e-9,-0.1*u)]); t0=mturn(np.vstack([pre,R_[1:][S[1:]<=4*u]]))
            if t0<25: A.say('   first arc, end %d: turn %.0f degrees: left'%(end+1,t0)); continue
            cands=[]
            for e in (6.0,4.5,3.0,2.0,1.0,0.0):
                if e*u>gap[end]-1.3*u or e*u>0.3*Lr: continue
                p0=back(e*u); d_in=un_(back(max(0.0,e*u-0.3*u))-back(e*u+0.3*u)); pr=np.array([back(y) for y in np.arange(e*u+1.5*u,e*u-1e-9,-0.1*u)])
                for l in (1.0,1.5,2.0,3.0,4.0,5.5,7.0):
                    if l*u>0.45*S[-1]: break
                    B_=f(l*u); tB=un_(f(l*u+0.3*u)-f(l*u-0.3*u))
                    for rho in (8.0,6.0,4.5,3.5,2.8,2.2,1.8,1.4,1.1,0.9,0.7):
                        D=dub.dubins(p0,d_in,B_,tB,rho*u,0.1*u)
                        if D is None or cum(D[0])[-1]>1.6*(l+e)*u+1.0*u: continue
                        cand=np.vstack([D[0],R_[S>l*u+0.05*u]]); mt=mturn(np.vstack([pr[:-1],cand[:len(D[0])+12]])); cands.append((mt,e+l,e,l,rho,cand)); break
            cands=[c for c in cands if c[0]<t0-8]; cands.sort(key=lambda c:(max(c[0],10.0)//4,c[1])); done=False
            for mt,_,e,l,rho,cand in cands[:40]:
                E2=list(E); E2[end]=e*u; nb=build(cand if end==0 else cand[::-1],*E2)
                if nb is None or nb[4]['score']<min(q0,0.7)-0.05: continue
                route=nb[0]; cur=nb; E=E2; done=True; A.say('   first arc, end %d: turn %.0f -> %.0f degrees (the arc begins %.1f SP earlier on the rest, %.1f SP of it laid again, circle of %.1f SP), quality %.2f -> %.2f'%(end+1,t0,mt,e,l,rho,q0,nb[4]['score'])); break
            if not done: A.say('   first arc, end %d: turn %.0f degrees: no rounder course with the same diagram (%d tried)'%(end+1,t0,len(cands)))
        arc,newP,newz,zc,q,rest,zrest=cur; upd=dict(route=arc,newP=newP,newz=newz,zclean=zc,q=q)
        if E[0]>0 or E[1]>0:                                         # the old course of the longer arc: the pieces of the rest and the old arc
            a_,za_=cutline(rest0,zrest0,Lr-E[0],Lr) if E[0]>0 else (old0[:1],zold0[:1]); b_,zb_=cutline(rest0,zrest0,0.0,E[1]) if E[1]>0 else (old0[-1:],zold0[-1:])
            upd.update(rest=rest,zrest=zrest,old=np.vstack([a_[:-1] if E[0]>0 else a_[:0],old0,b_[1:] if E[1]>0 else b_[:0]]),zold=np.r_[za_[:-1] if E[0]>0 else za_[:0],zold0,zb_[1:] if E[1]>0 else zb_[:0]])
        pl.update(upd)
    except AssertionError as e: A.say('   first arc: ends not rounded: '+repr(e))
    return pl
def settle(pl,Aft):
    if pl is None: return pl
    if GLOB():                                                     # (the settled arc is the one that is rounded: the settling lays the arc anew)
        pl=_settle(pl,Aft); r0_=pl['route']; pl=round_route(pl,Aft)
        if pl['route'] is not r0_ and T.FINAL[0] is not None: T.FINAL[0]['ref']=pl['newP'].copy()
        return pl
    g=pl['G']; ACTIVE[0]=np.vstack([pl['old'],pl['route']])/g
    if pl.get('fixed'): T.FINAL[0]=None
    else: pl=_settle(pl,Aft)
    if not pl.get('hug') and not pl.get('fixed'):                  # the ends of the arc are rounded: the arc leaves the strand in its direction (stiffness, hardly any tension)
        typ=pl['plan']['typ']; del SMOO[:]; best,nb,q0=relax(pl['route'].copy(),pl['rest'],pl['zrest'],lambda n: A.lifted_heights(n,0,None,typ),Aft,g,0.03,0.25,int(env('ROUND','10')),0.8)
        if SMOO: A.say('   laid arc: ripples (turning that cancels) %.0f -> %.0f degrees (width %.1f SP, %d times), quality %.2f -> %.2f'%SMOO[-1])
        if best is not None and (nb or (SMOO and SMOO[-1][1]<SMOO[-1][0])):
            arc,q1,newP,newz,zc=best; A.say('   ends rounded: %d rounds, arc %.0f -> %.0f SP, quality %.2f -> %.2f'%(nb,ln(pl['route'])/g/SP,ln(arc)/g/SP,q0,q1)); pl.update(route=arc,newP=newP,newz=newz,zclean=zc)
            if T.FINAL[0] is not None: T.FINAL[0]['ref']=newP.copy()
        pl=slide(pl,Aft)
        if int(env('ROUNDPLAIN','1')):                               # what is left of a corner at an end of the arc (as for the first arc of part 3)
            r0_=pl['route']; pl=round_route(pl,Aft)
            if pl['route'] is not r0_ and T.FINAL[0] is not None: T.FINAL[0]['ref']=pl['newP'].copy()
    ACTIVE[0]=np.vstack([pl['old'],pl['route']])/g; VIEW['check']=np.vstack([pl['old'],pl['route']]); return pl
SLIDE=int(env('SLIDE','0')); SLID=[]
def cutline(poly,zz,s0,s1):
    """the part of the open polyline between the arc lengths s0 and s1 (ends interpolated), and its heights"""
    S=cum(poly); s0=max(0.0,s0); s1=min(S[-1],s1); pt=lambda s_: np.array([np.interp(s_,S,poly[:,0]),np.interp(s_,S,poly[:,1])]); k=(S>s0+1e-9)&(S<s1-1e-9)
    return np.vstack([pt(s0),poly[k],pt(s1)]),np.r_[np.interp(s0,S,zz),np.asarray(zz)[k],np.interp(s1,S,zz)]
def part(X_,u0,u1):
    """the part of the polyline between the (fractional) indices u0 and u1, and the indices of its points"""
    n=len(X_)-1; u0=float(np.clip(u0,0,n)); u1=float(np.clip(u1,0,n)); us=np.r_[u0,np.arange(int(np.floor(u0))+1,int(np.ceil(u1))),u1]; us=us[np.r_[True,np.diff(us)>1e-9]]
    i=np.minimum(us.astype(int),n-1); f=us-i; return X_[i]*(1-f)[:,None]+X_[i+1]*f[:,None],us
def slide(pl,Aft):
    """the arc is laid down together with the next piece of its strand at one or both ends: this piece passes one crossing (where it does
    not pass like the arc) and keeps it, but the crossing may slide along the other strand.  So the arc need not come back to its old end
    by a turn that the tidying takes out afterwards.  The new place of the whole piece is its place in the tidied picture, carried back"""
    if not SLIDE or pl is None or pl.get('hug') or not Aft[0] or T.FINAL[0] is None: return pl
    from scipy.interpolate import RBFInterpolator
    from move2 import seg_cross_count
    import fastgeom
    try:
        g=pl['G']; route,rest,zrest,old,zold=pl['route'],pl['rest'],np.asarray(pl['zrest'],float),pl['old'],np.asarray(pl['zold'],float); typ=pl['plan']['typ']; sg=1.0 if typ=='over' else -1.0; H=3.3
        assert len(zrest)==len(rest) and len(zold)==len(old),'heights'
        newP0=pl['newP']; ex=extract(newP0,pl['zclean']); tot=ex['total']; La=ln(route); Lr=ln(rest); ps=sorted(ex['passes'],key=lambda p_:p_[0]); where={}
        for p_ in ps: where.setdefault(p_[1],[]).append(p_[0])
        rp=[p_ for p_ in ps if p_[0]>La+1e-9]                      # the passes on the rest, from the end of the arc on
        if len(rp)<4: return pl
        lim=lambda gap: min(0.5*gap,gap-1.3*SP*g,env('SLIDEEXT','5')*SP*g); gb=rp[1][0]-rp[0][0]; ga=rp[-1][0]-rp[-2][0]; E={}
        if ga>2.6*SP*g and rp[-1][2]!=typ: E['a']=(tot-rp[-1][0])+lim(ga)
        if gb>2.6*SP*g and rp[0][2]!=typ: E['b']=(rp[0][0]-La)+lim(gb)
        if not E: return pl
        dl=1.0*SP*g; cnt=lambda L_: max(4,int(L_/(0.3*SP*g))+1)
        def build(ea,eb):
            if ea and sum(La+eb<s_<tot-ea for s_ in where[rp[-1][1]])!=1: return 'the crossing at the start is with the moving piece itself'
            if eb and sum(La+eb<s_<tot-ea for s_ in where[rp[0][1]])!=1: return 'the crossing at the end is with the moving piece itself'
            Ca,zCa=cutline(rest,zrest,Lr-ea,Lr) if ea else (route[:1],zrest[-1:]); Cb,zCb=cutline(rest,zrest,0,eb) if eb else (route[-1:],zrest[:1]); restn,zrestn=cutline(rest,zrest,eb,Lr-ea)
            def split(X_):
                """the (fractional) indices at which the sliding pieces end: a little after the first and before the last crossing with the rest"""
                m=len(X_)-1; Pc=np.vstack([X_[:-1],restn[:-1]]); I,T_,J,U=fastgeom.intersections(Pc); sel=(I<m)&(J>=m); u=np.sort(I[sel]+T_[sel]); S=cum(X_); sa=np.interp(u,np.arange(m+1),S)
                assert len(u)>=(1 if ea else 0)+(1 if eb else 0),'crossings missing'
                a_=np.interp(sa[0]+dl,S,np.arange(m+1)) if ea else 0.0; b_=np.interp(sa[-1]-dl,S,np.arange(m+1)) if eb else float(m)
                if len(u)>1 and ea: a_=min(a_,(u[0]+u[1])/2)
                if len(u)>1 and eb: b_=max(b_,(u[-1]+u[-2])/2)
                assert b_-a_>1,'no arc between the sliding pieces'
                return a_,b_
            def hfun(X_):
                a_,b_=split(X_); idx=np.arange(len(X_)); return np.where((idx<a_)|(idx>b_),-sg*H,sg*H)
            W0=np.vstack([Ca[:-1],route,Cb[1:]]); rec=[]; best,nb,q0=relax(resample_open(W0,max(8,int(ln(W0)/(0.5*SP*g))+1)),restn,zrestn,None,Aft,g,0.35,0.15,int(env('TAUTS','160')),env('SLIDEQ','0.6'),hfun=hfun,rec=rec)
            if best is None: return 'the longer piece is another diagram'
            Wn,q1,Pc,newz,zc=best; Lt=ln(np.vstack([Pc,Pc[:1]]))/g/SP; tn=turns(Wn,g,2.5)[1].max(); info='whole curve %.0f SP, sharpest turn %.0f degrees, quality %.2f, %d rounds'%(Lt,tn,q1,nb)
            Wo=np.vstack([Ca[:-1],old,Cb[1:]]); zWo=np.r_[zCa[:-1],zold,zCb[1:]]; ia0,ib0=split(Wo); ia1,ib1=split(Wn); na=cnt(ea) if ea else 1; nb_=cnt(eb) if eb else 1; nm=max(cnt(ln(old)),cnt(ln(Wn)))
            def three(X_,a_,b_,vals=None):
                """the two sliding pieces and the arc between them, each with a fixed number of points; with vals, the values at these points"""
                out_=[]
                for (u0,u1,c_) in ((0,a_,na),(a_,b_,nm),(b_,len(X_)-1,nb_)):
                    Y,us=part(X_,u0,u1); S=cum(Y) if len(Y)>1 else np.zeros(1); t_=np.linspace(0,1,c_)*S[-1]
                    out_.append((np.c_[np.interp(t_,S,Y[:,0]),np.interp(t_,S,Y[:,1])] if len(Y)>1 else np.repeat(Y,c_,0), np.interp(np.interp(t_,S,us) if len(Y)>1 else np.full(c_,us[0]),np.arange(len(X_)),vals) if vals is not None else None))
                return out_
            join=lambda ps_: np.vstack([ps_[0][:-1],ps_[1],ps_[2][1:]]) if ps_[0].ndim==2 else np.r_[ps_[0][:-1],ps_[1],ps_[2][1:]]
            To=three(Wo,ia0,ib0,zWo); Tn=three(Wn,ia1,ib1,np.r_[zc[:len(Wn)-1],zc[len(Wn)-1]]); o=join([t_[0] for t_ in To]); r=join([t_[0] for t_ in Tn]); zo=join([t_[1] for t_ in To]); zcc=join([t_[1] for t_ in Tn])
            ia=na-1; ib=ia+nm-1; n=len(o); idx=np.arange(n); fam=[(To[0][0],To[2][0])]
            for X_ in rec:
                try: a_,b_=split(X_); t3=three(X_,a_,b_); fam.append((t3[0][0],t3[2][0]))
                except AssertionError: pass
            fam.append((Tn[0][0],Tn[2][0])); K=len(fam)-1; oa,ra_=o[ia:ib+1],r[ia:ib+1]; sm_=np.linspace(0,1,nm)*max(ln(oa),ln(ra_)); sig=3*SP*g
            def path(t,fam=fam,K=K):                                # the sliding pieces go the way of the tightening; the arc flies and meets them
                x=t*K; q0_=min(int(x),K-1); f=x-q0_; Sa=(1-f)*fam[q0_][0]+f*fam[q0_+1][0]; Sb=(1-f)*fam[q0_][1]+f*fam[q0_+1][1]; arc=fly(oa,ra_,t)
                arc=arc+(Sa[-1]-arc[0])*np.exp(-(sm_/sig)**2)[:,None]+(Sb[0]-arc[-1])*np.exp(-((sm_[-1]-sm_)/sig)**2)[:,None]; return np.vstack([Sa[:-1],arc,Sb[1:]])
            bad=None; rng=([(0,ia+1)] if ea else [])+([(ib,n)] if eb else [])
            for tt in np.linspace(0,1,33):                          # on the way, a sliding piece crosses its strand once and nothing else
                Wt=path(tt)
                for i0,i1 in rng:
                    if seg_cross_count(Wt[i0:i1],restn)[0]!=1: bad=tt
            if bad is not None: return 'on the way (t = %.2f) a sliding piece crosses something else ('%bad+info+')'
            zL=np.where((idx<ia)|(idx>ib),-sg*H,0.0); zL[ia:ib+1]=A.lifted_heights(nm,0,None,typ); hl=(idx>=ia)&(idx<=ib)
            return dict(cost=Lt+0.15*max(0.0,tn-90),Lt=Lt,tn=tn,q=q1,fr=nb,info=info,upd=dict(old=Wo,zold=zWo,route=Wn,rest=restn,zrest=zrestn,newP=Pc,newz=newz,zclean=zc),
                        mix=dict(M=n,o=o,r=r,zo=zo,zL=zL,zc=zcc,hl=hl,path=path))
        Lt0=ln(np.vstack([newP0,newP0[:1]]))/g/SP; tn0=turns(route,g,2.5)[1].max(); base=Lt0+0.15*max(0.0,tn0-90); best=None
        A.say('   slide: without, whole curve %.0f SP, sharpest turn %.0f degrees, cost %.0f'%(Lt0,tn0,base))
        for nm in (('a','b'),('a',),('b',)):
            if not all(x in E for x in nm): continue
            res=build(E.get('a',0.0) if 'a' in nm else 0.0,E.get('b',0.0) if 'b' in nm else 0.0)
            if isinstance(res,str): A.say('   slide %s: %s'%('+'.join(nm),res)); continue
            A.say('   slide %s: %s, cost %.0f'%('+'.join(nm),res['info'],res['cost']))
            if best is None or res['cost']<best[1]['cost']-0.5: best=(nm,res)
        if best is None or best[1]['cost']>base-env('SLIDEGAIN','1.5'): SLID.append(None); return pl
        nm,res=best; pl.update(res['upd']); pl['mix']=res['mix']; T.FINAL[0]=None; SLID.append((nm,Lt0,res['Lt'],tn0,res['tn'])); A.say('   slide %s taken'%'+'.join(nm))
    except AssertionError as e:
        A.say('   slide failed: '+repr(e))
    return pl
def fly(o,r,t):
    """the arc on its way: between the old and the new place, without the corners of the mean of two curves"""
    X_=(1-t)*o+t*r; w=4*t*(1-t)
    if w<1e-3: return X_
    Y=X_.copy()
    for _ in range(40):
        L_=np.zeros_like(Y); L_[1:-1]=(Y[:-2]+Y[2:])/2-Y[1:-1]; Y[2:-2]+=0.5*L_[2:-2]
    return X_+w*(Y-X_)
_src=inspect.getsource(sys.modules[A.__name__]); _i=_src.index('def do_elementary2('); _j=_src.index('\ndef ',_i+10); _s=_src[_i:_j]
_f="    poly = np.vstack([old, route[::-1]])\n"; assert _s.count(_f)==1
_a="    if gain < 1.5 and need <= 1.0:\n"; _b="        mv.cam.rescale(mean, f)\n        P, z = pl['P'], pl['z']\n"; _c="    QLOG.append((tag, 'route',"; _d="state((1 - t) * o + t * r, zL, zrest)"; _e="    for k in range(26):\n"
for _x in (_a,_b,_c,_d,_e): assert _s.count(_x)==1,_x
_ns=vars(A); _ns['G_']=G; _ns['settle_']=settle; _ns['fly_']=fly
_s=_s.replace(_f,_f+"    if pl.get('mix'):\n        M, o, r, zo, zL, zc_arc = (pl['mix'][k_] for k_ in ('M', 'o', 'r', 'zo', 'zL', 'zc')); hl_mask = np.r_[pl['mix']['hl'][:-1], np.zeros(len(rest) - 1, bool)]\n")
exec(_s.replace(_a,"    if True:\n").replace(_b,_b+"        G_[0] = pl['G']\n").replace(_c,"    pl = settle_(pl, A)\n"+_c).replace(_d,"state(pl['mix']['path'](t) if pl.get('mix') else fly_(o, r, t), zL, zrest)").replace(_e,"    for k in range(22):\n"),_ns)
T._de=_ns['do_elementary2']; A.do_elementary2=T.elementary
class Fixed(dict):                                                # every frame is kept: no scene is made faster by leaving frames out
    def update(self,*a,**k): pass
    def __getitem__(self,k): return 1.0
    def get(self,k,d=None): return 1.0
X.RATE=Fixed()
# ---- the tidying
# NOTIDY: nothing is tidied between two arc moves.  BACK: a file of backcalc2.py; the last tidying before a 4-move goes on to the
# picture in which the arc moves after this 4-move find the strands where the tidyings would bring them (the adjustment in advance)
NOTIDY=int(env('NOTIDY','0')); SKIP=[]; BACKN=env('BACKN','170'); BLOG=[]
BACKS=[pickle.load(open(f_,'rb')) for f_ in os.environ.get('BACK','').split(':') if f_]; BACK=BACKS[0] if BACKS else None; BUSED=[]     # (several files: each is used once, where its first picture is reached)
TD=[]; FORCE=[None]; NOTURN=[False]
def tdump(kind_,st,last=True):
    """TDUMP: the pictures (natural scale) at the end of every local tidying and before every 4-move, for backcalc3.py"""
    if not os.environ.get('TDUMP') or len(sys.argv)<3: return
    TD.append(dict(kind=kind_,P=np.array(st[0],float),z=np.array(st[1],float),g=float(G[0]),last=bool(last)))
    pickle.dump(TD,open(os.path.join(sys.argv[1],'tdump_%02d.pkl'%int(sys.argv[2])),'wb'))
def advance(out):
    """the states of the adjustment in advance, if out ends with the picture from which a file starts"""
    if len(BUSED)>=len(BACKS): return None
    from tight import even
    a_=even(out[-1][0],0.25*SP)[0]; why=[]
    for i_,B_ in enumerate(BACKS):
        if i_ in BUSED: continue
        q0=B_['states'][0][0]; b_=even(q0,0.1*SP)[0]; d_=cKDTree(b_).query(a_)[0].max()/SP
        if abs(B_['g']-G[0])>1e-6 or d_>0.15: why.append('file %d: factor %.4f / %.4f, apart %.2f SP'%(i_+1,G[0],B_['g'],d_)); continue
        BUSED.append(i_); return [list(B_['states'][1:])]+([list(B_['states_alt'][1:])] if B_.get('states_alt') else [])
    A.say('   adjustment in advance: this is not the picture of a file ('+'; '.join(why)+')'); return None
# GLOBADJ: the picture X_1 of part 3 (after its first arc move, with room for the next arcs).  The first tightening of the whole curve
# ends at this picture if it is reached straight; else the adjustment follows the tightening as a motion of its own
GADJ=pickle.load(open(os.environ['GLOBADJ'],'rb')) if os.environ.get('GLOBADJ') else None; GLOG=[]
def glob_target(e_):
    Y,zY=GADJ['target']; return (Y+(_cen(e_[0])[1]-_cen(Y)[1]),zY)
# WAYDSS: a straight motion between two pictures is taken only if the strands stay apart on the way (as far as in the nearer of the two
# pictures, at most WAYDSS SP).  Before, only the diagram was tested on the way, and two strands could nearly touch in the middle of a
# motion between two pictures with room (part 15: 0.09 SP before the 4-move, 0.34 SP after it).
WAYDSS=env('WAYDSS','1.0'); WLOG=[]
def way_room(pc,g):
    """the smallest distance of two strands (SP) on the way of the straight pieces pc"""
    return min(quality(((1-t_)*p_[0]+t_*p_[1])*g,p_[2],SP*g)['dss'] for p_ in pc for t_ in (0.125,0.25,0.375,0.5,0.625,0.75,0.875))
def fewest(full,c0,g,need=None,node_ok=None):
    """the fewest straight pieces through the states full (from each state to the farthest one that is reached straight, with the same
    diagram and with room on the way; two consecutive states are always joined if the diagram stays).  Returns (pieces, nodes, room) or None"""
    need=WAYDSS if need is None else need; dss_=[quality(o_[0]*g,o_[1],SP*g)['dss'] for o_ in full]; pieces=[]; i_=0; nodes=[0]; low=9e9; n_=len(full)
    while i_<n_-1:
        for j_ in range(n_-1,i_,-1):
            if node_ok is not None and j_<n_-1 and j_>i_+1 and not node_ok(dss_[j_]): continue
            pc=W.way([full[i_],full[j_]],c0)
            if None in pc: continue
            r_=way_room(pc,g) if need>0 else 9e9
            if r_>=min(need,dss_[i_],dss_[j_])-0.02 or j_==i_+1: pieces+=pc; i_=j_; nodes.append(j_); low=min(low,r_); break
        else: return None
    return pieces,nodes,low
_tidy=T.tidy
def tidy(mv,P,z,n,steps_,frames,focus,fwm):
    act=ACTIVE[0]; loc=act is not None and not T.END[0] and not GLOB(); lt=light(); g=G[0]
    if NOTIDY and loc and lt:                                      # another arc move follows: the picture stays as it is
        ACC.append(np.asarray(act,float)*g); ACTIVE[0]=None; T.FINAL[0]=None; SKIP.append(len(mv.rec)); A.say('   (no tidying: another arc move follows; %d places kept for the tidying before the 4-move)'%len(ACC)); return P,z,quality(P,z,SP)
    try: return tidy_(mv,P,z,n,steps_,frames,focus,fwm)
    finally:
        if loc and lt: ACC.append(np.asarray(act,float)*g); A.say('   (light tidying: another arc move follows; %d places kept for the tidying after the last one)'%len(ACC))
        elif loc: del ACC[:]
def tidy_(mv,P,z,n,steps_,frames,focus,fwm):
    act=ACTIVE[0]; ACTIVE[0]=None; forced=FORCE[0]; FORCE[0]=None
    if forced is None and (act is None or T.END[0] or GLOB()):
        first_=GADJ is not None and not GLOG and GLOB() and not T.END[0]
        if first_ and T.FINAL[0] is not None and abs(T.FINAL[0]['g']-G[0])<1e-9:
            try:
                s0=first(P/G[0],z); tg=glob_target(_turn(s0,T.FINAL[0]['st']))
                if W.dg(*tg)[1]==W.dg(*s0)[1] and None not in W.way([s0,tg],W.dg(*s0)[1]): T.FINAL[0]['st']=tg; NOTURN[0]=True; GLOG.append('direct'); A.say('   adjustment in advance: the first tightening goes straight to the picture with room for the next arcs')
                else: A.say('   adjustment in advance: the picture with room for the next arcs is not reached straight from here')
            except AssertionError as e: A.say('   adjustment in advance: '+repr(e))
        try: res=_tidy(mv,P,z,n,steps_,frames,focus,fwm)
        finally: NOTURN[0]=False
        if first_ and not GLOG:                                     # as a motion of its own after the tightening
            GLOG.append('after'); s0=first(res[0]/G[0],res[1]); FORCE[0]=dict(out=[s0],adv=[glob_target(s0)]); r2=tidy_(mv,res[0],res[1],n,steps_,frames,focus,fwm); res=(r2[0],r2[1],r2[2])+tuple(res[3:])
        return res
    g=G[0]; L0=cumlen(P)[0][-1]/g/SP; fin=T.FINAL[0] if forced is None else None; out=None if forced is None else list(forced['out']); rate=mv.rate; mv.rate=1.0
    if forced is None: T.FINAL[0]=None
    try:
        if out is None and fin is not None and abs(fin['g']-g)<1e-9 and abs(P.min(0)-fin['ref'].min(0)).max()<0.2*SP and abs(P.max(0)-fin['ref'].max(0)).max()<0.2*SP:
            s0=first(P/g,z)
            if None not in W.way([s0,fin['st']],W.dg(*s0)[1]): out=[s0,fin['st']]
            else: A.say('   the known final picture is not reached straight')
        if out is None and forced is None: out=pres_end(P,z,g,act)
        if out is None: out,_=local_states(P/g,z,act)
    except AssertionError as e:
        A.say('   local tidying refused: '+repr(e)); mv.rate=rate; return P,z,quality(P,z,SP)
    qs=[quality(o[0]*g,o[1],SP*g)['score'] for o in out]; A.say('   quality of the states: '+' '.join('%.2f'%q for q in qs))
    if qs[-1]<min(0.15,qs[0]-0.05):                                 # the last state is worse than the picture before the tidying: the last good state is taken
        pickle.dump((P,z,g,act,out),open(os.path.join(sys.argv[1],'badtidy_%d.pkl'%len(LOG)),'wb')); k_=max(i for i,q in enumerate(qs) if q>=min(0.15,qs[0]-0.05)); out=out[:k_+1]; A.say('   the last state was bad: state %d taken'%k_)
    c0=W.dg(*out[0])[1]; nxt=NEXT[0] if forced is None else None; s1=anticipate(out[-1],nxt)
    if s1 is not None:
        if None not in W.way([out[0],s1],c0): out=[out[0],s1]; ANTDONE[0]=nxt[2]
        else: A.say('   room for the next arc: not reached straight, left out'); ANT.pop()
    if forced is None: tdump('tidy',out[-1],nxt is None)
    advs=([list(forced['adv'])] if forced is not None and forced.get('adv') else advance(out)) if nxt is None else None; nmax=90; adv=None
    for adv_ in (advs or []):
        if any(W.dg(*s_)[1]!=c0 for s_ in adv_): A.say('   adjustment in advance: a state of the file is another diagram, left out'); continue
        full=out+adv_; pieces=W.way([full[0],full[-1]],c0); how='one straight motion together with the tidying'
        if (None in pieces or int(env('GUIDEDALWAYS','1'))) and int(env('GUIDED','1')):   # small straight steps towards the picture, the curve smoothed after each: it is smoothed while it moves (also where one straight motion would do: that crumples the strands on the way)
            import guided as GD
            gd=GD.guided(out[0],adv_[-1],c0,N=int(env('BACKSTEPS','24')),sig=env('BACKSIG','3'),say=A.say,tidy=(env('BACKLAM','0.44'),0.06,int(env('BACKTS','0')),env('REP','2.7'),env('BACKANG','0.5')),amin=env('BACKAMIN','40'))
            if gd is not None:
                full,pieces=gd
                ev=GD.even_path(full,c0,sig_t=env('BACKSIGT','2.5'),sub=int(env('BACKSUB','4')),say=A.say) if int(env('BACKEVEN','1')) else None   # no shaking from step to step
                if ev is not None: pieces=ev
                how='%d small straight steps, the curve smoothed after each (tightened where two strands cross at less than %.0f degrees), together with the tidying'%(len(pieces),env('BACKAMIN','40'))
                out=full; adv=adv_; nmax=BACKN; BLOG.append((how,len(adv_))); A.say('   adjustment in advance: '+how); break
        if None not in pieces and WAYDSS>0:                         # one straight motion: only if the strands stay apart on the way
            r_=way_room(pieces,g); e_=min(quality(full[0][0]*g,full[0][1],SP*g)['dss'],quality(full[-1][0]*g,full[-1][1],SP*g)['dss'])
            if r_<min(WAYDSS,e_)-0.02: A.say('   adjustment in advance: on one straight motion the strands would come as near as %.2f SP: more pieces'%r_); pieces=[None]
        if None in pieces:                                          # the fewest straight pieces: from each state to the farthest one that is reached straight (with room on the way)
            dss_=[quality(o_[0]*g,o_[1],SP*g)['dss'] for o_ in full]
            for lim_,need_ in ((env('BACKDSS','1.3'),WAYDSS),(0.0,WAYDSS),(0.0,0.0)):   # first only by way of pictures in which the strands have room
                fw=fewest(full,c0,g,need_,(lambda d_,l_=lim_: d_>=l_))
                if fw is None: pieces=[None]; A.say('   adjustment in advance: %d states, by way of pictures with strands at least %.1f SP apart, at least %.1f SP on the way: no way'%(len(full),lim_,need_)); continue
                pieces,nodes,low_=fw; WLOG.append(('advance',len(pieces),low_))
                A.say('   adjustment in advance: %d states, by way of pictures with strands at least %.1f SP apart: states %s; on the way the strands stay %.2f SP apart'%(len(full),lim_,' '.join('%d (%.1f SP)'%(n_,dss_[n_]) for n_ in nodes),low_)); break
            how='%d straight pieces'%len(pieces)
        if None in pieces: A.say('   adjustment in advance: no way of straight pieces'); continue
        out=full; adv=adv_; nmax=BACKN; BLOG.append((how,len(adv_))); A.say('   adjustment in advance: '+how); break
    if adv is None:
        if forced is not None: mv.rate=rate; A.say('   adjustment in advance (a motion of its own): nothing done'); return P,z,quality(P,z,SP)
        pieces=W.way([out[0],out[-1]],c0)
        if None in pieces and PEND and PEND[-1] in ('local','local+steps','steps','file') and int(env('PENDALL','1')):   # the way of the tidying itself, state by state (a few straight pieces between far states would crumple the strands on the way)
            import guided as GD
            pieces=[q_ for i_ in range(len(out)-1) for q_ in W.way([out[i_],out[i_+1]],c0)]
            if None not in pieces:
                ev=GD.even_path(out,c0,sig_t=env('BACKSIGT','2.5'),sub=int(env('BACKSUB','4')),say=A.say)
                if ev is not None: pieces=ev
                nmax=BACKN; A.say('   the tidying follows its %d states (%d pieces)'%(len(out),len(pieces)))
        if None not in pieces and WAYDSS>0 and len(out)>2:          # one straight motion: only if the strands stay apart on the way; else the fewest pieces through the states of the tidying
            r_=way_room(pieces,g); e_=min(quality(out[0][0]*g,out[0][1],SP*g)['dss'],quality(out[-1][0]*g,out[-1][1],SP*g)['dss'])
            if r_<min(WAYDSS,e_)-0.02:
                fw=fewest(out,c0,g)
                if fw is not None and fw[2]>r_+0.05:
                    A.say('   local tidying: on one straight motion the strands would come as near as %.2f SP; %d straight pieces through the states %s instead (%.2f SP)'%(r_,len(fw[0]),' '.join(map(str,fw[1])),fw[2])); pieces=fw[0]; WLOG.append(('tidy',len(pieces),fw[2]))
                else: A.say('   local tidying: on one straight motion the strands come as near as %.2f SP, and no way through the states is better'%r_)
        if None in pieces: pieces=W.way(out,c0)
    lin=[p for p in pieces if p is not None]
    if len(lin)<len(pieces) or not lin:
        A.say('   local tidying: no straight motion, left as it is'); mv.rate=rate; return P,z,quality(P,z,SP)
    d=[0.0]+list(np.cumsum([np.linalg.norm(p[0]-p[1],axis=1).max() for p in lin])); s=mv.cam.s; px=d[-1]*g*s; N=int(np.clip(px/env('TPX','3.0'),24,nmax)); cam=mv.cam
    save=(mv.title,mv.sub,mv.badge); mv.title=('Taking out the slack (isotopy of the plane)','弛みを縮める（平面上の変形）') if forced is None else ('Making room for the next arcs (isotopy of the plane)','次に動かす弧の場所を空ける（平面上の変形）'); mv.sub=('The crossings stay the same.','交点の数と上下関係は変わらない'); mv.badge=A.TIDY
    if forced is not None: N=int(np.clip(d[-1]/SP*7*3.0/env('TPX','3.0'),24,nmax))        # (the factor may still be the one of the first picture)
    X0,X1=lin[0][0]*g,lin[-1][1]*g; a=(np.array(cam.c,float),cam.s); b=fit(cam,X1); hold=inside(cam,a[0],a[1],X0,4) and inside(cam,a[0],a[1],X1,4) and 0.87<b[1]/a[1]<1.15
    if not hold: VIEW.update(mode='move',a=a,b=b,t=0.0); VLOG.append('tidy')
    for j in range(N):
        e=A.ease((j+1)/N); x=d[-1]*e; i=min(int(np.searchsorted(d,x,'right'))-1,len(lin)-1); t=(x-d[i])/max(d[i+1]-d[i],1e-12); VIEW['t']=e; mv.frame(((1-t)*lin[i][0]+t*lin[i][1])*g,lin[i][2])
    VIEW['mode']='hold'; P,z=out[-1][0]*g,out[-1][1]
    for j in range(int(env('PAUSE','8'))): mv.frame(P,z)
    L1=cumlen(P)[0][-1]/g/SP; LOG.append((L0,L1,d[-1]/SP,N,len(lin),hold)); mv.title,mv.sub,mv.badge=save; mv.rate=rate
    A.say('   local tidying: length %.0f -> %.0f SP, way %.1f SP, %d frames, %d pieces, view %s'%(L0,L1,d[-1]/SP,N,len(lin),'kept' if hold else 'moved'))
    return P,z,quality(P,z,SP)
# ---- room for the next arc: the tidying before an arc move already brings the strands near the new place of the arc to where they
#      lie after that move and its tidying; then the arc can be laid down as it lies in the tidied picture, without a tight turn
CUR=[None]; ANT=[]; ANTDONE=[None]; A0,A1,ATW0,ATURN,AMAX=env('ANT0','4'),env('ANT1','9'),env('ANTW','5'),env('ANTTURN','110'),env('ANTMAX','4')
def turns(route,g,ATW=None):
    """the points of the arc (natural scale) and how far the arc turns within ATW SP around each of them, in degrees"""
    ATW=ATW or ATW0
    r_=resample_open(route/g,max(12,int(ln(route/g)/(0.25*SP))+1)); tg=np.diff(r_,axis=0); tg/=np.maximum(np.linalg.norm(tg,axis=1),1e-12)[:,None]; hw=max(1,int(round(ATW/0.25/2)))
    an=np.degrees(np.arctan2(tg[:-1,0]*tg[1:,1]-tg[:-1,1]*tg[1:,0],(tg[:-1]*tg[1:]).sum(1))); c=np.r_[0,np.cumsum(an)]
    return r_,np.array([abs(c[min(len(c)-1,i+hw)]-c[max(0,i-hw)]) for i in range(len(r_))])
def laid(P,z,nxt):
    """the plan of the arc move nxt in the picture P, z, the arc as it would be laid down, and the states of the tidying after it"""
    B,kind,hl,Aft=nxt; g=G[0]; keep=(ACTIVE[0],T.FINAL[0],len(SHAPE),len(T.SETTLE),VIEW.get('check'))
    try:
        if not A.iso_ok(P,z,B): return None
        pl=plan_local(P,z,B,Aft,kind,hl)
        if pl is None: return None
        pl=settle(dict(pl),Aft); fin=T.FINAL[0]; return pl,fin
    finally:
        ACTIVE[0],T.FINAL[0]=keep[0],keep[1]; del SHAPE[keep[2]:]; del T.SETTLE[keep[3]:]
        if keep[4] is None: VIEW.pop('check',None)
        else: VIEW['check']=keep[4]
def anticipate(st,nxt):
    """st: a picture (natural scale) of the diagram before the arc move nxt = (B, kind, hl, Aft).  If the arc would be laid down with a
    sharp turn, the strands near this turn are brought to where they lie after the move and its tidying.  Returns the new picture, or None"""
    if nxt is None or os.environ.get('ANT','0')=='0': return None
    from scipy.interpolate import RBFInterpolator
    B,kind,hl,Aft=nxt; g=G[0]; P=st[0]*g; z=st[1]; keepA=ACTIVE[0]
    if kind not in ('PU-over','PU-under') or not Aft[0]: return None
    try:
        A.MUTE=True; res=laid(P,z,nxt)
        if res is None: return None
        pl,fin=res; route=pl['route']; r_,tn=turns(route,g); t0=tn.max()
        if t0<ATURN: A.MUTE=False; A.say('   next arc: turns by at most %.0f degrees within %.0f SP, no room needed'%(t0,ATW0)); return None
        La=ln(route/g); ACTIVE[0]=np.vstack([pl['old'],route])/g; p=(pl['newP']/g,pl['zclean']); out,_=T.states(*p); tr=T.track(p,out)
        if tr is None: return None
        Bs,S_,tot=tr; mk=S_>La; keep=[0]
        for i in range(1,len(out)):
            if i==len(out)-1 or np.linalg.norm(Bs[i+1]-Bs[keep[-1]],axis=1).max()>1.2*SP: keep.append(i)
        k=max(1,int(mk.sum()//400)); Xp=st[0].copy()
        for i in range(1,len(keep)):                               # the plane follows the rest of the curve through the tidying that comes after the move
            src=Bs[keep[i-1]][mk][::k]; Xp=Xp+RBFInterpolator(src,Bs[keep[i]][mk][::k]-src,kernel='thin_plate_spline',smoothing=1e-10)(Xp)
        hot=r_[tn>=ATURN]; wf=lambda X_: (lambda x: x*x*(3-2*x))(np.clip((A1-cKDTree(hot).query(X_)[0]/SP)/(A1-A0),0,1))
        disp=(Xp-st[0])*wf(st[0])[:,None]; mx=np.linalg.norm(disp,axis=1).max()/SP; c0=W.dg(*st)[1]; q0=quality(P,z,SP*g)['score']; A.MUTE=False
        if mx<0.3: return None
        for lam in (1.0,0.7,0.45,0.25):
            lam=min(lam,lam*AMAX/mx); Pn=st[0]+lam*disp
            if W.dg(Pn,z)[1]!=c0: continue
            try: s1=tighten(Pn,z,rep=REP,phases=((0.44,0.06,48),),wfun=wf)[0][-1]                   # the corners that this leaves are rounded
            except AssertionError: s1=first(Pn,z)
            q1=quality(s1[0]*g,s1[1],SP*g)['score']
            if q1<min(q0,0.8)-0.1: continue
            A.MUTE=True; res=laid(s1[0]*g,s1[1],nxt); A.MUTE=False
            if res is None: continue
            t1=turns(res[0]['route'],g)[1].max(); L1=ln(res[0]['route'])/g
            if L1>1.2*La: A.say('   room for the next arc (%.2f): the arc would take another way (%.0f -> %.0f SP), left out'%(lam,La/SP,L1/SP)); continue
            if t1>t0-15: A.say('   room for the next arc (%.2f): the turn stays (%.0f -> %.0f degrees), left out'%(lam,t0,t1)); continue
            ANT.append((lam,lam*mx,t0,t1,q0,q1)); A.say('   room for the next arc (%.2f): strands moved by up to %.1f SP; sharpest turn of the arc %.0f -> %.0f degrees; quality %.2f -> %.2f'%ANT[-1]); return s1
        A.say('   room for the next arc: not possible (sharpest turn %.0f degrees)'%t0); return None
    except AssertionError as e:
        A.MUTE=False; A.say('   room for the next arc failed: '+repr(e)); return None
    finally:
        A.MUTE=False; ACTIVE[0]=keepA
def room_scene(mv,P,z,nxt):
    """a scene of its own, where no tidying comes before the arc move (after a 4-move that changes two crossings)"""
    g=G[0]; s0=first(P/g,z); s1=anticipate((P/g,z),nxt)             # (the plan of the arc depends on the points of the picture: the picture itself is taken)
    if s1 is None: return P,z
    lin=W.way([s0,s1],W.dg(*s0)[1])
    if None in lin: A.say('   room for the next arc: no straight motion'); return P,z
    d=np.linalg.norm(lin[0][0]-lin[0][1],axis=1).max(); N=int(np.clip(d*g*(mv.cam.s or 400)/3.0,24,90)); save=(mv.title,mv.sub,mv.badge,mv.right,mv.rate); mv.rate=1.0
    mv.title=('Making room for the next arc (isotopy of the plane)','次に動かす弧の場所を空ける（平面上の変形）'); mv.sub=('The crossings stay the same.','交点の数と上下関係は変わらない'); mv.badge=A.TIDY; mv.right=('','')
    for j in range(int(env('PAUSE','8'))): mv.frame(lin[0][0]*g,lin[0][2])
    for j in range(N):
        t=A.ease((j+1)/N); mv.frame(((1-t)*lin[0][0]+t*lin[0][1])*g,lin[0][2])
    P,z=s1[0]*g,s1[1]
    for j in range(int(env('PAUSE','8'))): mv.frame(P,z)
    mv.title,mv.sub,mv.badge,mv.right,mv.rate=save; ANTDONE[0]=nxt[2]; return P,z
_reid=X.reidemeister
def reidemeister(mv,P,z,frames,end,name,right,tidy=True):
    CUR[0]=(frames,end)
    try:
        if frames and ANTDONE[0] is not frames[0][2]:
            P,z=room_scene(mv,P,z,(frames[0][0],frames[0][1],frames[0][2],frames[1][0] if len(frames)>1 else end))
        return _reid(mv,P,z,frames,end,name,right,tidy)
    finally: CUR[0]=None; NEXT[0]=None
X.reidemeister=reidemeister
# ADUMP: the pictures before and after every arc move are dumped (kinds 'pre', 'post'; for fwd_uni.py).
# FWALLS: a file {number of the arc move in this part: line}: the route of that arc may not cross the line (given in the coordinates of
# the picture before the arc move; it goes along if the scene shifts the picture).  See rev_fix.py: on which side an arc goes round the diagram.
import move as _mv
FWALLS=pickle.load(open(os.environ['FWALLS'],'rb')) if os.environ.get('FWALLS') else {}; WALL=[]; CURP=[None]; NARC=[0]
_ob=_mv.Raster.obstacles; _rinit0=_mv.Raster.__init__
def _rinit(self,P,*a_,**k_):
    _rinit0(self,P,*a_,**k_); self._ab=(1.0,np.zeros(2))
    if CURP[0] is not None and WALL:
        lo0,hi0=CURP[0].min(0),CURP[0].max(0); lo1,hi1=np.asarray(P).min(0),np.asarray(P).max(0); k=int(np.argmax(hi0-lo0)); a_s=float((hi1-lo1)[k]/(hi0-lo0)[k]); self._ab=(a_s,lo1-a_s*lo0)
_mv.Raster.__init__=_rinit
_mv.Raster.obstacles=lambda self,polylines: _ob(self,list(polylines)+[self._ab[0]*np.asarray(w_,float)+self._ab[1] for w_ in WALL])
def elem(mv,P,z,B,Aft,kind,hl,tag):
    NARC[0]+=1; WALL[:]=[np.asarray(FWALLS[NARC[0]],float)] if NARC[0] in FWALLS else []; CURP[0]=np.array(P,float)
    if WALL: A.say('   arc move %d: with a line that the new place of the arc may not cross'%NARC[0])
    if os.environ.get('ADUMP'): TD.append(dict(kind='pre',P=np.array(P,float)/G[0],z=np.array(z,float),g=float(G[0]),last=False,frame=np.array(P,float)))
    try: res=elem_(mv,P,z,B,Aft,kind,hl,tag)
    finally: WALL[:]=[]
    if os.environ.get('ADUMP') and isinstance(res,tuple) and len(res)>=2:
        TD.append(dict(kind='post',P=np.array(res[0],float)/G[0],z=np.array(res[1],float),g=float(G[0]),last=False,frame=np.array(res[0],float))); pickle.dump(TD,open(os.path.join(sys.argv[1],'tdump_%02d.pkl'%int(sys.argv[2])),'wb'))
    return res
def elem_(mv,P,z,B,Aft,kind,hl,tag):
    NEXT[0]=None
    if os.environ.get('DUMP'): pickle.dump((P,z,B,Aft,kind,hl,G[0]),open(os.path.join(sys.argv[1],'arc_%s.pkl'%re.sub(r'[^0-9A-Za-z]+','_',tag).strip('_')),'wb'))
    if CUR[0] is not None:
        fr,end=CUR[0]
        for j,f in enumerate(fr):
            if f[0] is B and f[2] is hl:
                if j+1<len(fr): NEXT[0]=(fr[j+1][0],fr[j+1][1],fr[j+1][2],fr[j+2][0] if j+2<len(fr) else end)
                break
    return T.elementary(mv,P,z,B,Aft,kind,hl,tag)
A.do_elementary2=elem
A.tidy=tidy; M.A.tidy=tidy
if hasattr(M.X.A,'tidy'): M.X.A.tidy=tidy
_dtw=M.do_twist
def pre4(mv,P,z):
    """before a 4-move: the picture is dumped; an adjustment as a motion of its own, if a file starts from this picture"""
    s0_=first(P/G[0],z); tdump('pre4',s0_)
    if len(BUSED)<len(BACKS) and not GLOB():
        right=mv.right; mv.right=('',''); FORCE[0]=dict(out=[s0_]); P,z,_q=tidy_(mv,P,z,None,None,None,None,None); mv.right=right
    return P,z
# CLASP: if the diagram before a 4-move has symmetries, the clasp of the move can be taken at several places (ribbon.strands takes the one
# with the shortest faces).  After an adjustment in advance, the pictures of the next part are fixed, so the clasp must be the one that
# the file of the adjustment names (backcalc3.py: 'clasp', the places of its two crossings in the target).
import ribbon as _RB
_strands0=M.strands
def _strands(P,z,B,tw):
    cl=[BACKS[i_].get('clasp') for i_ in BUSED if BACKS[i_].get('clasp') is not None]
    if not cl and len(tw)==2 and os.environ.get('CLASPALT'):        # CLASPALT: not the usual clasp but the other one (the usual choice depends on the lengths of faces, so it can differ from the choice of the reference run)
        ex=extract(P,z); isos=list(_RB.all_isomorphisms(B[:2],(ex['n'],ex['adj']))); T0={g_[B[2].index(l_)] for l_ in tw} if False else None
        r0=_strands0(P,z,B,tw); x0={r0[0]['passes'][q_][1] for q_ in r0[1]}; alt=[g_ for g_ in isos if {g_[B[2].index(l_)] for l_ in tw}!=x0]
        if not alt: A.say('   CLASPALT: the diagram has no other clasp for this 4-move (%d symmetries)'%len(isos)); return r0
        A.say('   the diagram has %d symmetries: the other clasp is taken (CLASPALT)'%len(isos)); orig=_RB.all_isomorphisms; _RB.all_isomorphisms=lambda *a_: iter(alt)
        try: return _strands0(P,z,B,tw)
        finally: _RB.all_isomorphisms=orig
    if not cl or len(tw)!=2: return _strands0(P,z,B,tw)
    want=np.asarray(cl[-1],float)*G[0]; ex=extract(P,z); pts=A.crossing_points(P,ex,set(range(ex['n']))); ks=list(pts.keys()); X_=np.array([pts[k_] for k_ in ks]); T_=set()
    for w_ in want:
        d_=np.linalg.norm(X_-w_,axis=1); j_=int(np.argmin(d_))
        if d_[j_]>1.5*SP*G[0]: A.say('   clasp of the file: no crossing at its place (%.1f SP), the usual choice'%(d_[j_]/SP/G[0])); return _strands0(P,z,B,tw)
        T_.add(ks[j_])
    isos=list(_RB.all_isomorphisms(B[:2],(ex['n'],ex['adj']))); keep=[g_ for g_ in isos if {g_[B[2].index(l_)] for l_ in tw}==T_]
    if not keep: A.say('   clasp of the file: not a clasp of this 4-move, the usual choice'); return _strands0(P,z,B,tw)
    if len(keep)<len(isos): A.say('   the diagram has %d symmetries: the clasp is the one of the adjustment in advance'%len(isos))
    orig=_RB.all_isomorphisms; _RB.all_isomorphisms=lambda *a_: iter(keep)
    try: return _strands0(P,z,B,tw)
    finally: _RB.all_isomorphisms=orig
M.strands=_strands
_dsw=M.do_swap
def do_swap(mv,P,z,B,tw,Dp,tag):
    P,z=pre4(mv,P,z); return _dsw(mv,P,z,B,tw,Dp,tag)
M.do_swap=do_swap
def do_twist(mv,P,z,B,tw,k,Dp,tag):
    P,z=pre4(mv,P,z)
    n0=len(mv.rec); del ACC[:]; NEXT[0]=None; res=_dtw(mv,P,z,B,tw,k,Dp,tag)
    A.say('   after the 4-move: the diagram is %s'%('the expected one' if A.iso_ok(res[0],res[1],Dp) else 'NOT the expected one'))
    for r in reversed(mv.rec[n0:]):
        if 'outline' in r: ACTIVE[0]=np.asarray(r['outline'][0],float)/G[0]; break
    return res
M.do_twist=do_twist
if __name__=='__main__':
    M.main()
    if len(sys.argv)>2 and int(sys.argv[2])<17:                    # the factor at the end of the last part, for a run that goes on in another process
        fn_=os.path.join(sys.argv[1],'factor_%02d.txt'%(int(sys.argv[2])+1))
        if not os.path.exists(fn_): open(fn_,'w').write(repr(float(G[0])))
    A.say('slides: '+' '.join('-' if t is None else '%s(%.0f->%.0f SP, %.0f->%.0f deg)'%('+'.join(t[0]),*t[1:]) for t in SLID)); A.say('wider arcs (crossings added before + after): '+' '.join('%d+%d'%t for t in WIDER)); A.say('room for the next arc: %d times; strands moved by up to (SP) and sharpest turn (degrees): %s'%(len(ANT),'; '.join('%.1f, %.0f -> %.0f'%t[1:4] for t in ANT))); A.say('local tidyings: %d, way %.0f SP, frames %d, views moved: %s'%(len(LOG),sum(l[2] for l in LOG),sum(l[3] for l in LOG),VLOG)); A.say('settled: %d fully, %d partly, of %d'%(sum(t[0]==1 for t in T.SETTLE),sum(0<t[0]<1 for t in T.SETTLE),len(T.SETTLE)))
