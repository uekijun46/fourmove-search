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
WIDE=int(env('WIDE','2')); WIDER=[]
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
def plan_local(P,z,B,Aft,kind,hl):
    if T.MODE[0]=='R2': return _pt(P,z,B,Aft,kind,hl)
    g=G[0]; cands=[(0,0)]; pre,post=[],[]
    if WIDE and kind in ('PU-over','PU-under') and Aft[0]:
        try: pre,post=wider(P,z,B,kind,hl); cands=sorted(((a,b) for a in range(len(pre)+1) for b in range(len(post)+1)),key=lambda t:(t[0]+t[1],t))
        except (AssertionError,KeyError) as e: A.say('   wider arc: '+repr(e))
    best=None; rows=[]; mute=A.MUTE
    for a,b in cands:
        nS=len(SHAPE)
        try:
            A.MUTE=True; pl=T._pe2(P,z,B,Aft,kind,list(hl)+pre[:a]+post[:b])
            if pl is None: continue
            pl['G']=g
            try: pl=shape(pl,P,z,Aft); shp=SHAPE[-1]
            except AssertionError: shp=None
            if (a,b)!=(0,0) and shp is None: continue
            Lt=ln(np.vstack([pl['newP'],pl['newP'][:1]]))/g/SP; tn=turns(pl['route'],g,2.5)[1].max(); q=quality(pl['newP'],pl['zclean'],SP,near=pl['route'])['score']
            cost=Lt+0.15*max(0.0,tn-90); rows.append((a,b,ln(pl['old'])/g/SP,ln(pl['route'])/g/SP,Lt,tn,q,cost))
            if best is None: best=(cost,pl,shp,(a,b),q)
            elif q>=min(0.7,best[4]) and cost<best[0]-1.0: best=(cost,pl,shp,(a,b),q)
        except Exception as e: rows.append((a,b,repr(e)[:60]))
        finally: A.MUTE=mute; del SHAPE[nS:]
    if best is None: return None
    for r in rows:
        if len(rows)>1: A.say('   wider arc %d+%d: '%r[:2]+('lifted %.0f SP, laid %.0f SP, whole curve %.0f SP, sharpest turn %.0f degrees, quality %.2f, cost %.0f'%r[2:] if len(r)>3 else r[2])+('   <- taken' if r[:2]==best[3] else ''))
    if best[2] is not None: SHAPE.append(best[2])
    WIDER.append(best[3]); return best[1]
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
    qs=[quality(o[0]*g,o[1],SP)['score'] for o in out]; A.say('   quality of the states: '+' '.join('%.2f'%q for q in qs))
    if qs[-1]<min(0.15,qs[0]-0.05):                                 # the last state is worse than the picture before the tidying: the last good state is taken
        pickle.dump((P,z,g,act,out),open(os.path.join(sys.argv[1],'badtidy_%d.pkl'%len(LOG)),'wb')); k_=max(i for i,q in enumerate(qs) if q>=min(0.15,qs[0]-0.05)); out=out[:k_+1]; A.say('   the last state was bad: state %d taken'%k_)
    c0=W.dg(*out[0])[1]; nxt=NEXT[0]; NEXT[0]=None; s1=anticipate(out[-1],nxt)
    if s1 is not None:
        if None not in W.way([out[0],s1],c0): out=[out[0],s1]; ANTDONE[0]=nxt[2]
        else: A.say('   room for the next arc: not reached straight, left out'); ANT.pop()
    pieces=W.way([out[0],out[-1]],c0)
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
# ---- room for the next arc: the tidying before an arc move already brings the strands near the new place of the arc to where they
#      lie after that move and its tidying; then the arc can be laid down as it lies in the tidied picture, without a tight turn
NEXT=[None]; CUR=[None]; ANT=[]; ANTDONE=[None]; A0,A1,ATW0,ATURN,AMAX=env('ANT0','4'),env('ANT1','9'),env('ANTW','5'),env('ANTTURN','110'),env('ANTMAX','4')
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
        disp=(Xp-st[0])*wf(st[0])[:,None]; mx=np.linalg.norm(disp,axis=1).max()/SP; c0=W.dg(*st)[1]; q0=quality(P,z,SP)['score']; A.MUTE=False
        if mx<0.3: return None
        for lam in (1.0,0.7,0.45,0.25):
            lam=min(lam,lam*AMAX/mx); Pn=st[0]+lam*disp
            if W.dg(Pn,z)[1]!=c0: continue
            try: s1=tighten(Pn,z,rep=REP,phases=((0.44,0.06,48),),wfun=wf)[0][-1]                   # the corners that this leaves are rounded
            except AssertionError: s1=first(Pn,z)
            q1=quality(s1[0]*g,s1[1],SP)['score']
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
def elem(mv,P,z,B,Aft,kind,hl,tag):
    NEXT[0]=None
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
def do_twist(mv,P,z,B,tw,k,Dp,tag):
    n0=len(mv.rec); res=_dtw(mv,P,z,B,tw,k,Dp,tag)
    A.say('   after the 4-move: the diagram is %s'%('the expected one' if A.iso_ok(res[0],res[1],Dp) else 'NOT the expected one'))
    for r in reversed(mv.rec[n0:]):
        if 'outline' in r: ACTIVE[0]=np.asarray(r['outline'][0],float)/G[0]; break
    return res
M.do_twist=do_twist
if __name__=='__main__':
    M.main(); A.say('wider arcs (crossings added before + after): '+' '.join('%d+%d'%t for t in WIDER)); A.say('room for the next arc: %d times; strands moved by up to (SP) and sharpest turn (degrees): %s'%(len(ANT),'; '.join('%.1f, %.0f -> %.0f'%t[1:4] for t in ANT))); A.say('local tidyings: %d, way %.0f SP, frames %d, views moved: %s'%(len(LOG),sum(l[2] for l in LOG),sum(l[3] for l in LOG),VLOG)); A.say('settled: %d fully, %d partly, of %d'%(sum(t[0]==1 for t in T.SETTLE),sum(0<t[0]<1 for t in T.SETTLE),len(T.SETTLE)))
