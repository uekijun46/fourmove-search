"""trial: after every move the slack is taken out (string tension, strands keep a distance), in the place of the old tidying"""
import sys,os; sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
import numpy as np, pickle
import anim21 as M
from tight import tighten, SP, first
from quality import quality
from geom import extract, cumlen
A=M.A; G=[float(os.environ.get('G0','1'))]; LOG=[]
_n=A.normalise
def normalise(P,z,n,scale=None):
    r=_n(P,z,n,scale); G[0]*=r[3]; return r
A.normalise=normalise
REP=float(os.environ.get('REP','2.6'))
FINAL=[None]; SETTLE=[]
def states(Pn,z):
    """the states of the tightening of a picture (natural scale), and the lengths"""
    out,Ls=tighten(Pn,z,rep=REP); nc=extract(Pn,z)['n']
    for t_ in range(6):                                            # stopped too early: again from there
        if nc<3 or Ls[-1]/SP<17*nc: break
        o2,l2=tighten(*out[-1],rep=REP,phases=((2.2,0.16,1200),(1.0,0.10,800),(0.44,0.05,400))); A.say('   again: %.0f -> %.0f'%(l2[0]/SP,l2[-1]/SP)); out+=o2[1:]; Ls+=l2
        if l2[-1]>0.97*l2[0]: break
    return out,Ls
def track(p,sts):
    """the points of the picture p (taken along its edges), followed through the states: one array of points for every state, and the arc lengths on p"""
    import straight as W
    fa,Ea,pa,ta=W.edges(*p); m=len(pa); ns=[max(6,int(np.ceil(e[1]/(0.3*SP)))) for e in Ea]; ref=fa(np.array([e[0] for e in Ea])); out=[]
    S_=np.concatenate([(e[0]+(np.arange(n)+0.5)/n*e[1])%ta for e,n in zip(Ea,ns)])
    for q in sts:
        fb,Eb,pb,_=W.edges(*q); best=None
        if len(pb)!=m: return None
        for r in range(m):
            if pa==pb[r:]+pb[:r]:
                Y_=fb(np.array([Eb[(i+r)%m][0] for i in range(m)])); d=((ref-Y_)**2).sum()
                if best is None or d<best[0]: best=(d,r,Y_)
        if best is None: return None
        r=best[1]; ref=best[2]; out.append(np.vstack([fb(Eb[(i+r)%m][0]+(np.arange(n)+0.5)/n*Eb[(i+r)%m][1]) for i,n in enumerate(ns)]))
    return out,S_,ta
def settle(pl,Aft):
    """the moved arc is put where it lies after the slack is taken out.  The final picture is computed first; then the final arc is
    carried back along the tightening by deformations of the plane that follow the rest of the curve.  Its image is the new place of
    the arc: in the motion that follows, the arc stays where it is among its neighbours"""
    FINAL[0]=None
    if pl is None or not Aft[0] or pl.get('hug') or os.environ.get('SETTLE','1')=='0': return pl
    try:
        import straight as W
        from scipy.interpolate import RBFInterpolator
        from move import resample_open
        g=pl['G']; route=pl['route']; rest=pl['rest']; zrest=pl['zrest']; typ=pl['plan']['typ']; lifted=lambda n: A.lifted_heights(n,0,None,typ)
        p=(pl['newP']/g,pl['zclean']); out,Ls=states(*p); keep=[0]
        tr=track(p,out)
        if tr is None: return pl
        Bs,S_,tot=tr; ln=lambda x: np.linalg.norm(np.diff(x,axis=0),axis=1).sum(); La=ln(route/g); mk=S_>La                           # mk: the rest
        for i in range(1,len(out)):                                # states that are at most 1.2 SP apart
            if i==len(out)-1 or np.linalg.norm(Bs[i+1]-Bs[keep[-1]],axis=1).max()>1.2*SP: keep.append(i)
        o=np.argsort(S_); so=S_[o]; n=max(8,int(La/(0.5*SP))+1); s=np.linspace(0,La,n); se=np.r_[so[-1]-tot,so,so[0]+tot]
        at=lambda B_: (lambda Be: np.c_[np.interp(s,se,Be[:,0]),np.interp(s,se,Be[:,1])])(np.vstack([B_[o][-1:],B_[o],B_[o][:1]]))
        k=max(1,int(mk.sum()//400)); dv=np.linalg.norm(Bs[0]-Bs[-1],axis=1)/SP; rest_way=dv[mk].max(); old_way=dv.max(); m_=len(keep)-1; why=[]
        for fr_ in (1.0,0.6,0.35,0.2):                             # the arc of the final picture, or, if this fails, of a picture on the way
            kk=max(1,int(round(fr_*m_))); arc=at(Bs[keep[kk]])
            for i_ in range(kk,0,-1):                              # from the state keep[i_] back to the state keep[i_-1]
                src=Bs[keep[i_]][mk][::k]; arc=arc+RBFInterpolator(src,Bs[keep[i_-1]][mk][::k]-src,kernel='thin_plate_spline',smoothing=1e-10)(arc)
            ea,eb=route[0]/g-arc[0],route[-1]/g-arc[-1]
            arc=arc+ea*np.exp(-(s/(3*SP))**2)[:,None]+eb*np.exp(-((La-s)/(3*SP))**2)[:,None]; arc[0]=route[0]/g; arc[-1]=route[-1]/g
            arc=resample_open(arc,max(8,int(ln(arc)/(0.5*SP))+1))*g; newP=np.vstack([arc[:-1],rest[:-1]]); newz=np.r_[lifted(len(arc))[:-1],zrest[:-1]]; exn=extract(newP,newz)
            if not A.iso_ex(exn,Aft): why.append('another diagram'); continue
            zc=M.zprofile(newP,exn['passes'],exn['total']); q2=quality(newP,zc,SP,ex=exn,near=arc)
            if q2['score']<min(0.35,pl['q']['score']-0.05): why.append('quality %.2f'%q2['score']); continue
            s0=first(newP/g,zc)
            if None in W.way([s0,turn_(s0,out[-1])],W.dg(*s0)[1]): why.append('not straight'); continue
            A.say('   settle (%.2f%s): arc %.0f -> %.0f SP, ends off by %.2f %.2f SP, way %.1f, of the rest %.1f SP, %d states, quality %.2f -> %.2f'%(fr_,'; '+', '.join(why) if why else '',ln(route)/g/SP,ln(arc)/g/SP,np.linalg.norm(ea)/SP,np.linalg.norm(eb)/SP,old_way,rest_way,len(keep),pl['q']['score'],q2['score']))
            pl.update(route=arc,newP=newP,newz=newz,zclean=zc); FINAL[0]=dict(st=out[-1],g=g,ref=newP.copy()); SETTLE.append((fr_,old_way,rest_way)); break
        else:
            A.say('   settle: kept the route ('+', '.join(why)+')'); SETTLE.append((0,old_way,rest_way))
    except AssertionError as e:
        A.say('   settle failed: '+repr(e))
    return pl
def turn_(p,q):
    """q, turned and moved so that it lies as close as possible to p"""
    import straight as W
    pr=W.pair(p,q)
    if pr is None: return q
    A_,B_=pr; a_,b_=A_.mean(0),B_.mean(0); U_,_,V_=np.linalg.svd((B_-b_).T@(A_-a_)); D_=np.diag([1,np.sign(np.linalg.det(U_@V_))]); return ((q[0]-b_)@(U_@D_@V_)+a_,q[1])
END=[False]
def tidy(mv,P,z,n,steps_,frames,focus,fwm):
    g=G[0]; L0=cumlen(P)[0][-1]/g/SP; import straight as W
    fin=FINAL[0]; FINAL[0]=None; out=None
    try:
        if fin is not None and abs(fin['g']-g)<1e-9 and abs(P.min(0)-fin['ref'].min(0)).max()<0.2*SP and abs(P.max(0)-fin['ref'].max(0)).max()<0.2*SP:
            s0=first(P/g,z); e_=turn_(s0,fin['st'])
            if None not in W.way([s0,e_],W.dg(*s0)[1]): out=[s0,e_]; Ls=[L0*SP,cumlen(e_[0])[0][-1]]
            else: A.say('   the known final picture is not reached straight')
        if out is None and END[0] and os.environ.get('ENDTIDY','0')=='0':        # after the last 4-move: only the corners are rounded, the picture stays
            fin=None; out,Ls=tighten(P/g,z,rep=REP,phases=((0.44,0.06,int(os.environ.get('ENDSTEPS','32' if n>=3 else '16'))),))
        elif out is None:
            fin=None; out,Ls=states(P/g,z)
    except AssertionError as e:
        A.say('   tighten refused'); return _t(mv,P,z,n,steps_,frames,focus,fwm)
    c0=W.dg(*out[0])[1]; multi=W.extract(*out[0])['n']>=1
    def turn(p,q):                                                 # q, turned and moved so that it lies as close as possible to p
        pr=W.pair(p,q)
        if pr is None: return q
        A_,B_=pr; a_,b_=A_.mean(0),B_.mean(0); U_,_,V_=np.linalg.svd((B_-b_).T@(A_-a_)); D_=np.diag([1,np.sign(np.linalg.det(U_@V_))]); return ((q[0]-b_)@(U_@D_@V_)+a_,q[1])
    pieces=[None]
    if multi:
        end=out[-1] if fin is not None else turn(out[0],out[-1]); pieces=W.way([out[0],end],c0)     # one straight motion, if possible
        if None in pieces:
            keep=[out[0]]
            for q_ in out[1:]: keep.append(turn(keep[-1],q_))
            out=keep; pieces=W.way(out,c0)
        else: out=[out[0],end]
    s=mv.cam.s or 500; save=(mv.title,mv.sub,mv.badge); mv.title=('Taking out the slack (isotopy of the plane)','弛みを縮める（平面上の変形）'); mv.sub=('The crossings stay the same.','交点の数と上下関係は変わらない'); mv.badge=A.TIDY
    lin=[p for p in pieces if p is not None]; d=[0.0]+list(np.cumsum([np.linalg.norm(p[0]-p[1],axis=1).max() for p in lin])); mv_=d[-1]/SP
    if len(lin)<len(pieces) or not lin:
        from scipy.spatial import cKDTree
        d=[0.0]
        for a,b in zip(out,out[1:]): d.append(d[-1]+cKDTree(a[0]).query(b[0])[0].max())
        d=np.array(d); mv_=d[-1]/SP; N=int(np.clip(1.5*d[-1]*g*s/9,14,130)); A.say('   (not straight)')
        for j in range(N):
            i=int(np.argmin(np.abs(d-d[-1]*A.ease((j+1)/N)))); mv.frame(out[i][0]*g,out[i][1],focus=focus,fw=fwm*(1-A.ease((j+1)/12)))
    else:
        px=d[-1]*g*s; N=int(np.clip(1.5*px/(9 if px<350 else 5.5),16,140))
        for j in range(N):
            x=d[-1]*A.ease((j+1)/N); i=min(int(np.searchsorted(d,x,'right'))-1,len(lin)-1); t=(x-d[i])/max(d[i+1]-d[i],1e-12); X=(1-t)*lin[i][0]+t*lin[i][1]; mv.frame(X*g,lin[i][2],focus=focus,fw=fwm*(1-A.ease((j+1)/12)))
        A.say('   straight pieces: %d'%len(lin))
    LOG.append((L0,Ls[-1]/SP,mv_,N))
    mv.title,mv.sub,mv.badge=save; P,z=out[-1][0]*g,out[-1][1]; A.say('   slack: length %.0f -> %.0f SP, way %.1f SP, %d frames, factor %.2f'%(*LOG[-1],g))
    return P,z,quality(P,z,SP)
_t=A.tidy; A.tidy=tidy; M.A.tidy=tidy
if hasattr(M.X.A,'tidy'): M.X.A.tidy=tidy
def compact(P,z,B,tw,width=2.0):
    ex,ra,rb,par=M.strands(P,z,B,tw); ps=ex['passes']; m=len(ps); tot=ex['total']; ln=[(lambda x:min(x,tot-x))((ps[r[i+1]][0]-ps[r[i]][0])%tot)/SP/G[0] for r in (ra,rb) for i in range(len(tw)-1)]
    A.say('   edges of the twist region: '+' '.join('%.1f'%x for x in ln)); return ([],P,z) if max(ln)<16 else _p(P,z,B,tw,width)
_p=M.pull_in; M.pull_in=compact
import ribbon_ip as IP, math
S_A=('The red and the blue strand cross three times, at three crossings next to each other.','赤と青の 2 本は，となり合う 3 個の交点で交わっている')
S_B=('Cut the two strands at one end of the dotted region, turn this end by two full turns (four half twists), and reconnect.','点線の囲みの片端で 2 本を切り，その端を 2 回転（半ひねり 4 個分）させて，つなぎ直す')
def do_twist(mv,P,z,B,tw,k,Dp,tag):
    f=G[0]; Pn=P/f; ex=extract(Pn,z); g=IP.prepare(Pn,z,B,tw); best=None
    for end in (1,0):                                              # cut at the end with more room, if the pictures are right
        ok=all(M.ribbon_count(IP.make(g,t,0.0,end)[0])==B[0] for t in np.linspace(0,1,9)); Q,zq,_,_=IP.make(g,1.0,1.0,end); n1=M.ribbon_count(Q); rest=np.vstack([g['r1'][0],g['r2'][0]]); x=np.interp(g['b' if end else 'a'],g['ell'],np.arange(len(g['ell']))); m=g['M1'][int(round(x))]
        room=np.sort(np.linalg.norm(rest-m,axis=1))[0]/SP
        if ok and n1==B[0]-k+abs(k-4) and (best is None or room>best[0]): best=(room,end)
    if best is None:
        A.say(f'  {tag}: not in place, old scene'); return _dt(mv,P,z,B,tw,k,Dp,tag)
    end=best[1]; poly,free=IP.outline(g); A.say(f'  {tag}: turned in place, end {end}, room {best[0]:.1f} SP, crossings at '+' '.join('%.1f'%(x/SP) for x in g['li']))
    c=(poly.min(0)+poly.max(0))/2; rad=float(np.linalg.norm(poly-c,axis=1).max()); half=max(2.6*rad,9*SP); focus=((c-half)*f,(c+half)*f)
    if mv.zoom_gain(P,focus)<1.25: focus=None
    else: focus=A.cap_zoom(mv,P,focus,2.6)
    fwm=1.0 if focus is not None else 0.0; ease=M.ease
    def fr(t,spin,al,sub,glow=0.0,fw=fwm):
        Q,zq,hl,cut=IP.make(g,t,spin,end); mv.sub=sub; n=len(mv.rec); kw=dict(glow=hl,glow_a=glow) if glow>0.01 else {}
        if cut.any(): kw['cut']=cut
        mv.frame(Q*f,zq,hl=hl,focus=focus,fw=fw,rings=((c*f,rad*f,al),),**kw)
        for rec in mv.rec[n:]: rec['hl2']=np.packbits(g['second']); rec['outline']=((poly*f).astype(np.float32),float(al))
        return Q,zq
    for j in range(34): fr(0.0,0.0,0.0,S_A,glow=0.85*math.sin(math.pi*min(1.0,(j+1)/28))**0.7 if j<27 else 0.0,fw=fwm*ease((j+1)/24))
    for j in range(20): fr(ease((j+1)/16),0.0,ease((j+1)/12),S_B)
    for j in range(96): fr(1.0,ease((j+1)/96),1.0,S_B)
    for j in range(18): Q,zq=fr(1.0,1.0,1.0,S_B)
    for j in range(12): Q,zq=fr(1.0,1.0,1-ease((j+1)/12),S_B)
    ex=extract(Q,zq); zn=M.zprofile(Q,ex['passes'],ex['total']); assert A.iso_ok(Q,zn,Dp),'not the diagram after the move'
    return Q*f,zn,focus,fwm
import ribbon as RB
M.ribbon_count=RB.count; _dt=M.do_twist; M.do_twist=do_twist
from tight import taut_arc
import inspect
_pe2=A.plan_elem
def plan_taut(P,z,B,Aft,kind,hl):
    """the new place of the arc is made taut at once, so that the arc moves straight to where it stays"""
    if MODE[0]=='R2':
        try:
            pl=plan_r2(P,z,B,Aft,kind,hl)
        except AssertionError as e:
            A.say('   R2 plan failed: '+repr(e)); pl=None
        if pl is not None: pl['G']=G[0]
        return pl
    pl=_pe2(P,z,B,Aft,kind,hl)
    if pl is None: return None
    pl['G']=G[0]
    try:
        g=G[0]; typ=pl['plan']['typ']; rest=pl['rest']; zrest=pl['zrest']; lifted=lambda n: A.lifted_heights(n,0,None,typ)
        arc,l0,l1=taut_arc(pl['route']/g,rest/g,zrest,lifted,rep=REP); arc=arc*g
        newP=np.vstack([arc[:-1],rest[:-1]]); newz=np.r_[lifted(len(arc))[:-1],zrest[:-1]]; exn=extract(newP,newz)
        if A.iso_ex(exn,Aft):
            zc=M.zprofile(newP,exn['passes'],exn['total']); pl.update(route=arc,newP=newP,newz=newz,zclean=zc); TAUT.append((l0,l1))
        else: A.say('   taut arc: another diagram, kept the route')
    except Exception as e:
        A.say('   taut arc failed: '+repr(e))
    return pl
TAUT=[]; A.plan_elem=plan_taut
_s=inspect.getsource(A.do_elementary2); _a="    if gain < 1.5 and need <= 1.0:\n"; _b="        mv.cam.rescale(mean, f)\n        P, z = pl['P'], pl['z']\n"; assert _s.count(_a)==1 and _s.count(_b)==1
_ns=vars(A); _ns['G_']=G; _c="    QLOG.append((tag, 'route',"; assert _s.count(_c)==1; _ns['settle_']=settle
exec(_s.replace(_a,"    if True:                                                   # the view stays on the whole diagram\n").replace(_b,_b+"        G_[0] = pl['G']\n").replace(_c,"    pl = settle_(pl, A)\n"+_c),_ns)
_s=inspect.getsource(M.do_swap); _a="A.cap_zoom(mv, P, focus, 3.0)"; assert _s.count(_a)==1; exec(_s.replace(_a,"A.cap_zoom(mv, P, focus, float(os.environ.get('SWAPZ','1.8')))"),vars(M))
MODE=[None]
def plan_r2(P,z,B,Aft,kind,hl,info=False):
    """R2: the arc is taken back across the other arc of the face with two edges, and lies then along this arc, on its far side"""
    from scipy.spatial import cKDTree
    from move import resample_open
    import fastgeom
    g=G[0]; ex=extract(P,z); plan=A.plan_reroute2(P,z,ex,B,Aft,kind,hl,SP); rest=plan['rest']; old=plan['old_arc']; zrest=A.rest_heights(plan,z); zold=A.arc_heights(plan,z); typ=plan['typ']
    assert len(zrest)==len(rest) and len(zold)==len(old)
    ln=lambda q: np.linalg.norm(np.diff(q,axis=0),axis=1).sum(); cum=lambda q: np.r_[0,np.cumsum(np.linalg.norm(np.diff(q,axis=0),axis=1))]
    def cross():
        Pc=np.vstack([old[:-1],rest[:-1]]); I,T,J,U=fastgeom.intersections(Pc); m=len(old)-1; k=(I<m)&(J>=m); assert k.sum()==2 and ((I<m)&(J<m)).sum()==0,'the arc does not cross the rest twice'
        o=np.argsort(I[k]+T[k]); return (I[k]+T[k])[o],(J[k]+U[k]-m)[o]
    to,tr=cross(); So,Sr=cum(old),cum(rest); at=lambda S_,t: np.interp(t,np.arange(len(S_)),S_); between=(at(So,to[1])-at(So,to[0]))/g/SP
    if info: return between
    # the ends of the arc: about 3.2 SP before and after the two crossings, if the next crossing is far enough
    Pall=np.vstack([old[:-1],rest[:-1]]); ps=sorted(p[0] for p in ex['passes']); tot=ex['total']
    def room(pt,back):                                             # arc length from the point to the next pass of the curve, away from the arc
        S_=cumlen(P)[0]; i=int(np.argmin(np.linalg.norm(P-pt,axis=1))); s_=S_[i]; d=[((s_-x) if back else (x-s_))%tot for x in ps]; return min(d)
    want=3.2*SP*g
    ka=0; da=at(So,to[0]); ra=room(old[0],True)
    while ka<len(rest)-8 and da+(Sr[-1]-Sr[-1-ka])<want and (Sr[-1]-Sr[-1-ka])<0.55*ra: ka+=1
    kb=0; db=So[-1]-at(So,to[1]); rb=room(old[-1],False)
    while kb<len(rest)-8-ka and db+Sr[kb]<want and Sr[kb]<0.55*rb: kb+=1
    if ka: old=np.vstack([rest[-1-ka:-1],old]); zold=np.r_[zrest[-1-ka:-1],zold]; rest=rest[:len(rest)-ka]; zrest=zrest[:len(zrest)-ka]
    if kb: old=np.vstack([old,rest[1:kb+1]]); zold=np.r_[zold,zrest[1:kb+1]]; rest=rest[kb:]; zrest=zrest[kb:]
    to,tr=cross(); So,Sr=cum(old),cum(rest)
    # the other arc of the face, and the side on which the face lies
    R=lambda t: np.c_[np.interp(t,np.arange(len(rest)),rest[:,0]),np.interp(t,np.arange(len(rest)),rest[:,1])]; O=lambda t: np.c_[np.interp(t,np.arange(len(old)),old[:,0]),np.interp(t,np.arange(len(old)),old[:,1])]
    n_=max(12,int(abs(at(Sr,tr[1])-at(Sr,tr[0]))/(0.25*SP*g))); tb=np.linspace(tr[0],tr[1],n_); beta=R(tb); tang=np.gradient(beta,axis=0); tang/=np.linalg.norm(tang,axis=1)[:,None]; left=np.c_[-tang[:,1],tang[:,0]]
    om=O([(to[0]+to[1])/2])[0]; j=n_//2; side=np.sign(left[j]@(om-beta[j])); assert side!=0
    lifted=lambda n: A.lifted_heights(n,0,None,typ); keep=cum(rest); obst=rest[(keep>2.0*SP*g)&(keep<keep[-1]-2.0*SP*g)]; tree=cKDTree(resample_open(obst,max(8,int(ln(obst)/(0.2*SP*g)))) if len(obst)>4 else rest); ob=tree.data
    h=0.5*SP*g; bt=cKDTree(beta)
    for c in (1.35,1.0,0.75,0.55):
        c_=c*SP*g; ia=int(np.floor(to[0])); ib=int(np.ceil(to[1])); A0=old[:ia+1]; B0=old[ib:]
        A0=A0[:max(2,int(np.argmax(bt.query(A0)[0]<1.5*c_)) if (bt.query(A0)[0]<1.5*c_).any() else len(A0))]; db_=bt.query(B0)[0]<1.5*c_; B0=B0[min(len(B0)-2,len(B0)-int(np.argmax(db_[::-1])) if db_.any() else 0):]
        arc=np.vstack([A0,beta-side*c_*left,B0]); arc=resample_open(arc,max(8,int(ln(arc)/h)+1)); fx=2
        for it in range(1700):
            L_=np.zeros_like(arc); L_[1:-1]=(arc[:-2]+arc[2:])/2-arc[1:-1]; L2=np.zeros_like(arc); L2[1:-1]=(L_[:-2]+L_[2:])/2-L_[1:-1]     # tension, and stiffness: no corners at the ends
            V_=(0.5 if it<500 else 0.10)*L_[fx:-fx]-(0.0 if it<500 else 0.22)*L2[fx:-fx]; V_*=np.minimum(1,0.25*c_/np.maximum(np.linalg.norm(V_,axis=1),1e-12))[:,None]; arc[fx:-fx]+=V_; d,i=tree.query(arc[fx:-fx]); bad=d<c_
            if bad.any(): w=arc[fx:-fx]; v=w[bad]-ob[i[bad]]; w[bad]=ob[i[bad]]+v/np.maximum(d[bad],1e-12)[:,None]*c_
            if it%12==11:
                e0,e1=arc[:fx].copy(),arc[-fx:].copy(); arc=resample_open(arc,max(8,int(ln(arc)/h)+1)); arc[:fx]=e0; arc[-fx:]=e1
        newP=np.vstack([arc[:-1],rest[:-1]]); newz=np.r_[lifted(len(arc))[:-1],zrest[:-1]]; exn=extract(newP,newz)
        if A.iso_ex(exn,Aft):
            zc=M.zprofile(newP,exn['passes'],exn['total']); q=quality(newP,zc,SP,ex=exn,near=arc)
            A.say('   R2 (%s): the arc %.1f -> %.1f SP, %.2f SP from the other arc, ends moved by %d %d points, quality %.2f'%(typ,ln(old)/g/SP,ln(arc)/g/SP,c,ka,kb,q['score']))
            return dict(plan=plan,old=old,rest=rest,zrest=zrest,zold=zold,route=arc,newP=newP,newz=newz,zclean=zc,q=q,div=3.0,gates=[],hug=True)
    A.say('   R2: no place along the other arc'); return None
U_R2=('The blue arc is under at both crossings of a face with two edges; it can be pushed down and taken off.','青い弧は 2 つの交点でともに下を通る．奥へ下げて外してよい')
_de=A.do_elementary2
def elementary(mv,P,z,B,Aft,kind,hl,tag):
    if kind=='R1' and B[0]==1 and Aft[0]==0 and os.environ.get('UNKINK','1')=='1': return unkink(mv,P,z,tag)
    if kind!='R2' or os.environ.get('R2HUG','1')=='0': return _de(mv,P,z,B,Aft,kind,hl,tag)
    ln={}
    for k_ in ('R2','PU-under'):
        try: ln[k_]=plan_r2(P,z,B,Aft,k_,hl,info=True)
        except Exception as e: A.say('   R2 %s: %r'%(k_,e))
    A.say('   R2: the two arcs of the face: '+' '.join('%s %.1f SP'%(k_,v) for k_,v in ln.items())); order=sorted(ln,key=lambda k_:-ln[k_]); save=mv.sub; res=None; good=[]
    for k_ in order:                                               # the longer arc is taken back, if there is a place for it
        try:
            if plan_r2(P,z,B,Aft,k_,hl) is not None: good.append(k_)
        except Exception as e: A.say('   R2 %s: %r'%(k_,e))
    MODE[0]='R2'
    for k_ in good:
        n0=len(mv.rec); keep_=(G[0],np.array(mv.cam.c,float).copy(),mv.cam.s,mv.acc); mv.sub=U_R2 if k_=='PU-under' else save; res=_de(mv,P,z,B,Aft,k_,hl,tag)
        if res is not None:
            if k_=='PU-under':
                for r in mv.rec[n0:]: r['under']=True
            break
        del mv.rec[n0:]; G[0],mv.cam.c,mv.cam.s,mv.acc=keep_
    MODE[0]=None; mv.sub=save
    return res if res is not None else _de(mv,P,z,B,Aft,kind,hl,tag)
A.do_elementary2=elementary
def unkink(mv,P,z,tag):
    """R1 for a curve with one crossing: the smaller loop shrinks to a point (curve shortening flow); the loop is shown in red"""
    from move import resample_open
    import fastgeom
    N=420; cl=lambda q: np.vstack([q,q[:1]]); ex=extract(P,z); assert ex['n']==1; S_=cumlen(P)[0]; tot=S_[-1]; assert len(S_)==len(P)+1
    q=resample_open(cl(P),N+1)[:-1]; zr=np.interp(np.arange(N)/N*tot,S_,np.r_[z,z[0]])
    def loop(q):
        I,T,J,U=fastgeom.intersections(q)
        if len(I)==0: return None
        assert len(I)==1,'more than one crossing'
        i,j=int(I[0]),int(J[0]); return (i,j) if i<j else (j,i)
    i,j=loop(q); sh=(i+j)//2+N//2 if (j-i)<N/2 else (i+j)//2; q=np.roll(q,-sh,axis=0); zr=np.roll(zr,-sh)      # the curve begins in the middle of the larger loop
    er=extract(q,zr); assert er['n']==1; over_first=sorted(er['passes'])[0][2]=='over'; st=[]; dist=[0.0]
    def heights(q,over_first):
        e2=extract(q,np.sin(np.arange(len(q)))*1e-6)
        if e2['n']!=1: return None
        pp=sorted(e2['passes']); kinds=('over','under') if over_first else ('under','over'); return M.zprofile(q,[(p[0],p[1],k_)+tuple(p[3:]) for p,k_ in zip(pp,kinds)],e2['total'])
    zz=heights(q,over_first); assert zz is not None; st.append((q,zz,loop(q)))
    for it in range(6000):
        for _ in range(4): q=q+0.24*(np.roll(q,-1,0)+np.roll(q,1,0)-2*q)
        q=resample_open(cl(q),N+1)[:-1]; lp=loop(q); d=np.linalg.norm(q-st[-1][0],axis=1).max()
        if lp is None:
            st.append((q,np.zeros(N),None)); dist.append(dist[-1]+d); break
        if d>0.25*SP:
            zz=heights(q,over_first)
            if zz is None: continue
            st.append((q,zz,lp)); dist.append(dist[-1]+d)
    else: raise RuntimeError('the loop does not go away')
    D=np.array(dist); nf=int(np.clip(D[-1]/SP*2.2,60,110)); A.say('   R1: the loop shrinks, %d states, way %.1f SP, %d frames'%(len(st),D[-1]/SP,nf))
    def show(k_,glow=0.0):
        q,zz,lp=st[k_]; hl=np.zeros(N,bool)
        if lp is not None: hl[lp[0]:lp[1]+1]=True
        mv.frame(q,zz,hl=hl if hl.any() else None,**(dict(glow=hl,glow_a=glow) if glow>0.01 and hl.any() else {}))
    for k_ in range(30): show(0,glow=math.sin(math.pi*min(1.0,(k_+1)/22))**0.6 if k_<22 else 0.0)
    for k_ in range(nf): show(min(int(np.searchsorted(D,D[-1]*A.ease((k_+1)/nf),'left')),len(st)-1))
    for k_ in range(6): show(len(st)-1)
    q=st[-1][0]; return q,np.zeros(N),None,0.0
def gkeep(k_):
    """the factor between the picture and its natural size at the beginning of a part: kept in a file, for a run that is continued"""
    fn=os.path.join(sys.argv[1],'factor_%02d.txt'%k_)
    if os.path.exists(fn): G[0]=float(open(fn).read().replace('np.float64(','').replace(')',''))
    else: open(fn,'w').write(repr(float(G[0])))
_step=M.step
def step(mv,P,z,C,i):
    gkeep(i); return _step(mv,P,z,C,i)
M.step=step
_last=M.last
def last(mv,P,z,C):
    gkeep(17); END[0]=True
    try: return _last(mv,P,z,C)
    finally: END[0]=False
M.last=last
_ob=M.outer_bigon
def ob(P,z,B,tw):
    r=_ob(P,z,B,tw); pickle.dump((P,z,B,tw,r),open('/tmp/tight/ob%d.pkl'%len(ob.n),'wb')) if r else None; ob.n.append(1) if r else None; return r
ob.n=[]; M.outer_bigon=ob
if __name__=='__main__':
    M.main(); A.say('settled: %d fully, %d partly, of %d'%(sum(t[0]==1 for t in SETTLE),sum(0<t[0]<1 for t in SETTLE),len(SETTLE))); A.say('taut arcs: %d, length %.0f -> %.0f SP'%(len(TAUT),sum(t[0] for t in TAUT),sum(t[1] for t in TAUT)))
