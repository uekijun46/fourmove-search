import pickle, math, sys, numpy as np
import anim_build2 as A
from fourmove import build_curve
from geom import cumlen
def corners(Pn, hl, cut, sp, h=0.5, thr=50):
    S,L=cumlen(Pn); tot=S[-1]; s=S[:-1]
    Pc=np.vstack([Pn,Pn[:1]])
    def at(x):
        x%=tot; return np.stack([np.interp(x,S,Pc[:,0]),np.interp(x,S,Pc[:,1])],-1)
    cutpos=[s[i] for i in np.nonzero(cut)[0]]
    res=[]
    for i in np.nonzero(hl)[0]:
        if any(min(abs(s[i]-c),tot-abs(s[i]-c))<1.5*h*sp for c in cutpos): continue
        a=at(s[i]-h*sp); b=Pn[i]; c=at(s[i]+h*sp)
        u=b-a; v=c-b
        if np.linalg.norm(u)<1e-12 or np.linalg.norm(v)<1e-12: continue
        ang=math.degrees(math.acos(np.clip(u@v/np.linalg.norm(u)/np.linalg.norm(v),-1,1)))
        if ang>thr: res.append((ang,i))
    return res
if __name__=="__main__":
    mv=A.Movie('x.mp4',render=False)
    steps=[int(x) for x in sys.argv[1].split(',')] if len(sys.argv)>1 else range(2,28)
    for si in steps:
        P,z=(None,None)
        if P is None:
            import glob
            f=[g for g in glob.glob(f'v10_seg_*_state{si-1}.pkl')]
            if not f: continue
            P,z=pickle.load(open(f[0],'rb'))
        fr=A.steps[si-1]['frames']; B,_,move=fr[0]; Dp=fr[1][0]
        P,z,ex,plan,TH,sc=A.plan_fm(mv,P,z,B,move,Dp)
        out=[]
        for lam,th in ((0.999,0),(1,0),(1,TH*0.3),(1,TH*0.6),(1,TH)):
            Pn,zn,hl,cut=build_curve(P,z,ex,plan,lam,lam,th,A.SP)
            c=corners(Pn,hl,cut,A.SP)
            out.append((len(c), round(max([x[0] for x in c],default=0))))
        print(si, out, flush=True)
