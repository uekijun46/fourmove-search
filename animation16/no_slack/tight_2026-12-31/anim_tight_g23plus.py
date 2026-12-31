"""trial: after every move the slack is taken out (string tension, strands keep a distance), in the place of the old tidying"""
import sys,os; sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
import numpy as np, pickle
import anim21 as M
from tight import tighten, SP
from quality import quality
from geom import extract, cumlen
A=M.A; G=[1.0]; LOG=[]
_n=A.normalise
def normalise(P,z,n,scale=None):
    r=_n(P,z,n,scale); G[0]*=r[3]; return r
A.normalise=normalise
REP=float(os.environ.get('REP','2.6'))
def tidy(mv,P,z,n,steps_,frames,focus,fwm):
    g=G[0]; L0=cumlen(P)[0][-1]/g/SP
    try:
        out,Ls=tighten(P/g,z,rep=REP); nc=extract(P,z)['n']
        for t_ in range(6):                                        # stopped too early: again from there
            if nc<3 or Ls[-1]/SP<17*nc: break
            o2,l2=tighten(*out[-1],rep=REP,phases=((2.2,0.16,1200),(1.0,0.10,800),(0.44,0.05,400))); A.say('   again: %.0f -> %.0f'%(l2[0]/SP,l2[-1]/SP)); out+=o2[1:]; Ls+=l2
            if l2[-1]>0.97*l2[0]: break
    except AssertionError as e:
        A.say('   tighten refused'); return _t(mv,P,z,n,steps_,frames,focus,fwm)
    import straight as W
    c0=W.dg(*out[0])[1]; multi=W.extract(*out[0])['n']>=1
    def turn(p,q):                                                 # q, turned and moved so that it lies as close as possible to p
        pr=W.pair(p,q)
        if pr is None: return q
        A_,B_=pr; a_,b_=A_.mean(0),B_.mean(0); U_,_,V_=np.linalg.svd((B_-b_).T@(A_-a_)); D_=np.diag([1,np.sign(np.linalg.det(U_@V_))]); return ((q[0]-b_)@(U_@D_@V_)+a_,q[1])
    pieces=[None]
    if multi:
        end=turn(out[0],out[-1]); pieces=W.way([out[0],end],c0)     # one straight motion, if possible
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
_ns=vars(A); _ns['G_']=G; exec(_s.replace(_a,"    if True:                                                   # the view stays on the whole diagram\n").replace(_b,_b+"        G_[0] = pl['G']\n"),_ns)
_s=inspect.getsource(M.do_swap); _a="A.cap_zoom(mv, P, focus, 3.0)"; assert _s.count(_a)==1; exec(_s.replace(_a,"A.cap_zoom(mv, P, focus, float(os.environ.get('SWAPZ','1.8')))"),vars(M))
_ob=M.outer_bigon
def ob(P,z,B,tw):
    r=_ob(P,z,B,tw); pickle.dump((P,z,B,tw,r),open('/tmp/tight/ob%d.pkl'%len(ob.n),'wb')) if r else None; ob.n.append(1) if r else None; return r
ob.n=[]; M.outer_bigon=ob
if __name__=='__main__':
    M.main(); A.say('taut arcs: %d, length %.0f -> %.0f SP'%(len(TAUT),sum(t[0] for t in TAUT),sum(t[1] for t in TAUT)))
