"""The animation with local tidying: after an arc move only the neighbourhood of the old and the new place of the arc is tightened and
smoothed, the rest of the curve stays where it is; the view stays fixed while an arc moves and changes only together with a tidying,
if at all; the arc is laid down as a smooth curve at the place where it stays; every frame is kept (no uneven steps)."""
import sys,os,pickle,numpy as np,math,inspect,re
sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
import anim_tight as T
from anim_tight import M,A,G,SP,REP,extract,quality,cumlen,first,tighten
import straight as W
from scipy.spatial import cKDTree
from move import resample_open
X=M.X; env=lambda k,d: float(os.environ.get(k,d))
R0,R1,EXT,MARG,WMIN=env('LOC0','3'),env('LOC1','10'),env('EXT','9'),env('MARG','4'),env('WMIN','0.2')
ACTIVE=[None]; LOG=[]; SHAPE=[]; ln=lambda q: np.linalg.norm(np.diff(q,axis=0),axis=1).sum(); cum=lambda q: np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
def weights(act):
    tr=cKDTree(act)
    def w(Tp):
        x=np.clip((R1-tr.query(Tp)[0]/SP)/(R1-R0),0,1); return WMIN+(1-WMIN)*x*x*(3-2*x)
    return w
def local_states(Pn,z,act):
    """the tidying near the points act (natural scale); far from them the curve stays"""
    return tighten(Pn,z,rep=REP,phases=((0.44,0.06,96),(1.3,0.13,int(env('LOCSTEPS','640'))),(0.44,0.05,160)),wfun=weights(act))
_gstates=T.states; BUD=[]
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
else: T.states=lambda Pn,z: local_states(Pn,z,ACTIVE[0])
T.turn_=lambda p,q: q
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
def relax(arc,rest,zrest,lifted,Aft,g,ten,stf,rounds,floor):
    """the arc under tension and stiffness, kept away from the strands that it does not cross; the rest is fixed.  A round is taken only if
    the diagram is the same and the room does not fall below the floor.  Returns (arc, quality, newP, newz, zclean), rounds, first quality"""
    import fastgeom
    h=0.5*SP*g; rs=lambda a_: resample_open(a_,max(8,int(ln(a_)/h)+1)); fx=2; c_=1.2*SP*g
    def build(a_): return np.vstack([a_[:-1],rest[:-1]]),np.r_[lifted(len(a_))[:-1],zrest[:-1]]
    def score(a_):
        nP,nz=build(a_); e_=extract(nP,nz)
        if not A.iso_ex(e_,Aft): return None
        zc=M.zprofile(nP,e_['passes'],e_['total']); return quality(nP,zc,SP,ex=e_,near=a_)['score'],nP,nz,zc
    s0=score(arc)
    if s0 is None: return None,0,None
    kr=cum(rest); ob=rest[(kr>2.2*c_)&(kr<kr[-1]-2.2*c_)]; ob=resample_open(ob,max(8,int(ln(ob)/(0.2*SP*g)))); best=(arc,)+s0; nb=0; fl=min(s0[0],floor)-0.05
    for b in range(rounds):
        a_=best[0].copy(); m=len(a_)-1; Pc=np.vstack([a_[:-1],rest[:-1]]); I,T_,J,U=fastgeom.intersections(Pc); k_=(I<m)&(J>=m); Xc=Pc[I[k_]]+T_[k_][:,None]*(Pc[I[k_]+1]-Pc[I[k_]]) if k_.any() else np.zeros((0,2))
        free=np.ones(len(ob),bool) if not len(Xc) else cKDTree(Xc).query(ob)[0]>1.6*c_; tree=cKDTree(ob[free]) if free.any() else None; obf=ob[free]
        for it in range(25):
            L_=np.zeros_like(a_); L_[1:-1]=(a_[:-2]+a_[2:])/2-a_[1:-1]; L2=np.zeros_like(a_); L2[1:-1]=(L_[:-2]+L_[2:])/2-L_[1:-1]; V_=ten*L_[fx:-fx]-stf*L2[fx:-fx]
            V_*=np.minimum(1,0.2*c_/np.maximum(np.linalg.norm(V_,axis=1),1e-12))[:,None]; w=a_[fx:-fx]; w+=V_
            if tree is not None:
                d,i_=tree.query(w); bad=d<c_
                if len(Xc): bad&=cKDTree(Xc).query(w)[0]>1.6*c_
                if bad.any(): v=w[bad]-obf[i_[bad]]; w[bad]=obf[i_[bad]]+v/np.maximum(d[bad],1e-12)[:,None]*c_
        e0,e1=a_[:fx].copy(),a_[-fx:].copy(); a_=rs(a_); a_[:fx]=e0; a_[-fx:]=e1; s1=score(a_)
        if s1 is None or s1[0]<fl: break
        done=np.linalg.norm(resample_open(a_,60)-resample_open(best[0],60),axis=1).max()<0.02*SP*g; best=(a_,)+s1; nb+=1
        if done: break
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
    arc0=resample_open(route,max(8,int(ln(route)/(0.5*SP*g))+1)); best,nb,s0=relax(arc0,rest,zrest,lifted,Aft,g,0.35,0.15,int(env('TAUT','48')),0.8)
    assert best is not None,'the route with longer ends is another diagram'
    arc,q1,newP,newz,zc=best; SHAPE.append((ka,kb,nb,ln(route)/g/SP,ln(arc)/g/SP))
    A.say('   shape: ends longer by %.1f and %.1f SP, %d rounds, route %.0f -> %.0f SP, quality %.2f -> %.2f'%((Sr[-1]-Sr[-1-ka])/g/SP,Sr[kb]/g/SP,nb,ln(route)/g/SP,ln(arc)/g/SP,s0,q1))
    pl.update(old=old,route=arc,rest=rest,zrest=zrest,zold=zold,newP=newP,newz=newz,zclean=zc); return pl
_pt=T.plan_taut
def plan_local(P,z,B,Aft,kind,hl):
    if T.MODE[0]=='R2': return _pt(P,z,B,Aft,kind,hl)
    pl=T._pe2(P,z,B,Aft,kind,hl)
    if pl is None: return None
    pl['G']=G[0]
    try: pl=shape(pl,P,z,Aft)
    except AssertionError as e: A.say('   shape failed: '+repr(e))
    return pl
A.plan_elem=plan_local
_settle=T.settle
def settle(pl,Aft):
    if pl is None: return pl
    g=pl['G']; ACTIVE[0]=np.vstack([pl['old'],pl['route']])/g; pl=_settle(pl,Aft)
    if not pl.get('hug'):                                          # the ends of the arc are rounded: the arc leaves the strand in its direction (stiffness, hardly any tension)
        typ=pl['plan']['typ']; best,nb,q0=relax(pl['route'].copy(),pl['rest'],pl['zrest'],lambda n: A.lifted_heights(n,0,None,typ),Aft,g,0.03,0.25,int(env('ROUND','10')),0.8)
        if best is not None and nb:
            arc,q1,newP,newz,zc=best; A.say('   ends rounded: %d rounds, arc %.0f -> %.0f SP, quality %.2f -> %.2f'%(nb,ln(pl['route'])/g/SP,ln(arc)/g/SP,q0,q1)); pl.update(route=arc,newP=newP,newz=newz,zclean=zc)
            if T.FINAL[0] is not None: T.FINAL[0]['ref']=newP.copy()
    ACTIVE[0]=np.vstack([pl['old'],pl['route']])/g; VIEW['check']=np.vstack([pl['old'],pl['route']]); return pl
def fly(o,r,t):
    """the arc on its way: between the old and the new place, without the corners of the mean of two curves"""
    X_=(1-t)*o+t*r; w=4*t*(1-t)
    if w<1e-3: return X_
    Y=X_.copy()
    for _ in range(40):
        L_=np.zeros_like(Y); L_[1:-1]=(Y[:-2]+Y[2:])/2-Y[1:-1]; Y[2:-2]+=0.5*L_[2:-2]
    return X_+w*(Y-X_)
_src=inspect.getsource(sys.modules[A.__name__]); _i=_src.index('def do_elementary2('); _j=_src.index('\ndef ',_i+10); _s=_src[_i:_j]
_a="    if gain < 1.5 and need <= 1.0:\n"; _b="        mv.cam.rescale(mean, f)\n        P, z = pl['P'], pl['z']\n"; _c="    QLOG.append((tag, 'route',"; _d="state((1 - t) * o + t * r, zL, zrest)"; _e="    for k in range(26):\n"
for _x in (_a,_b,_c,_d,_e): assert _s.count(_x)==1,_x
_ns=vars(A); _ns['G_']=G; _ns['settle_']=settle; _ns['fly_']=fly
exec(_s.replace(_a,"    if True:\n").replace(_b,_b+"        G_[0] = pl['G']\n").replace(_c,"    pl = settle_(pl, A)\n"+_c).replace(_d,"state(fly_(o, r, t), zL, zrest)").replace(_e,"    for k in range(22):\n"),_ns)
T._de=_ns['do_elementary2']; A.do_elementary2=T.elementary
class Fixed(dict):                                                # every frame is kept: no scene is made faster by leaving frames out
    def update(self,*a,**k): pass
    def __getitem__(self,k): return 1.0
    def get(self,k,d=None): return 1.0
X.RATE=Fixed()
# ---- the tidying
_tidy=T.tidy
def tidy(mv,P,z,n,steps_,frames,focus,fwm):
    act=ACTIVE[0]; ACTIVE[0]=None
    if act is None or T.END[0]: return _tidy(mv,P,z,n,steps_,frames,focus,fwm)
    g=G[0]; L0=cumlen(P)[0][-1]/g/SP; fin=T.FINAL[0]; T.FINAL[0]=None; out=None; rate=mv.rate; mv.rate=1.0
    try:
        if fin is not None and abs(fin['g']-g)<1e-9 and abs(P.min(0)-fin['ref'].min(0)).max()<0.2*SP and abs(P.max(0)-fin['ref'].max(0)).max()<0.2*SP:
            s0=first(P/g,z)
            if None not in W.way([s0,fin['st']],W.dg(*s0)[1]): out=[s0,fin['st']]
            else: A.say('   the known final picture is not reached straight')
        if out is None: out,_=local_states(P/g,z,act)
    except AssertionError as e:
        A.say('   local tidying refused: '+repr(e)); mv.rate=rate; return P,z,quality(P,z,SP)
    c0=W.dg(*out[0])[1]; pieces=W.way([out[0],out[-1]],c0)
    if None in pieces: pieces=W.way(out,c0)
    lin=[p for p in pieces if p is not None]
    if len(lin)<len(pieces) or not lin:
        A.say('   local tidying: no straight motion, left as it is'); mv.rate=rate; return P,z,quality(P,z,SP)
    d=[0.0]+list(np.cumsum([np.linalg.norm(p[0]-p[1],axis=1).max() for p in lin])); s=mv.cam.s; px=d[-1]*g*s; N=int(np.clip(px/3.0,24,90)); cam=mv.cam
    save=(mv.title,mv.sub,mv.badge); mv.title=('Taking out the slack (isotopy of the plane)','弛みを縮める（平面上の変形）'); mv.sub=('The crossings stay the same.','交点の数と上下関係は変わらない'); mv.badge=A.TIDY
    X0,X1=lin[0][0]*g,lin[-1][1]*g; a=(np.array(cam.c,float),cam.s); b=fit(cam,X1); hold=inside(cam,a[0],a[1],X0,4) and inside(cam,a[0],a[1],X1,4) and 0.87<b[1]/a[1]<1.15
    if not hold: VIEW.update(mode='move',a=a,b=b,t=0.0); VLOG.append('tidy')
    for j in range(N):
        e=A.ease((j+1)/N); x=d[-1]*e; i=min(int(np.searchsorted(d,x,'right'))-1,len(lin)-1); t=(x-d[i])/max(d[i+1]-d[i],1e-12); VIEW['t']=e; mv.frame(((1-t)*lin[i][0]+t*lin[i][1])*g,lin[i][2])
    VIEW['mode']='hold'; P,z=out[-1][0]*g,out[-1][1]
    for j in range(int(env('PAUSE','8'))): mv.frame(P,z)
    L1=cumlen(P)[0][-1]/g/SP; LOG.append((L0,L1,d[-1]/SP,N,len(lin),hold)); mv.title,mv.sub,mv.badge=save; mv.rate=rate
    A.say('   local tidying: length %.0f -> %.0f SP, way %.1f SP, %d frames, %d pieces, view %s'%(L0,L1,d[-1]/SP,N,len(lin),'kept' if hold else 'moved'))
    return P,z,quality(P,z,SP)
A.tidy=tidy; M.A.tidy=tidy
if hasattr(M.X.A,'tidy'): M.X.A.tidy=tidy
_dtw=M.do_twist
def do_twist(mv,P,z,B,tw,k,Dp,tag):
    n0=len(mv.rec); res=_dtw(mv,P,z,B,tw,k,Dp,tag)
    for r in reversed(mv.rec[n0:]):
        if 'outline' in r: ACTIVE[0]=np.asarray(r['outline'][0],float)/G[0]; break
    return res
M.do_twist=do_twist
if __name__=='__main__':
    M.main(); A.say('local tidyings: %d, way %.0f SP, frames %d, views moved: %s'%(len(LOG),sum(l[2] for l in LOG),sum(l[3] for l in LOG),VLOG)); A.say('settled: %d fully, %d partly, of %d'%(sum(t[0]==1 for t in T.SETTLE),sum(0<t[0]<1 for t in T.SETTLE),len(T.SETTLE)))
