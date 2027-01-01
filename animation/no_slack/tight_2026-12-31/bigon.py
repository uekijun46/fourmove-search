import sys,pickle,numpy as np
sys.argv=['x','wpw','10']; sys.path.insert(0,'/tmp/tight')
import anim_local as L
from anim_local import *
A.LOGF=None; A.MUTE=True
for k in range(1,6):
    P,z,B,Aft,kind,hl,g=pickle.load(open('wpw/plan_%02d.pkl'%k,'rb')); G[0]=g
    pl=T._pe2(P,z,B,Aft,kind,hl); pl['G']=g; pl=L.shape(pl,P,z,Aft); typ=pl['plan']['typ']
    ex=extract(pl['newP'],pl['zclean']); La=ln(pl['route']); ps=sorted(ex['passes'],key=lambda p_:p_[0]); m=len(ps); pos={(p_[1],p_[2]):i for i,p_ in enumerate(ps)}
    arc=[p_ for p_ in ps if p_[0]<=La]; rp=[p_ for p_ in ps if p_[0]>La]; out=[]
    for side,(x,nb_) in (('start',(rp[-1],arc[0] if arc else None)),('end',(rp[0],arc[-1] if arc else None))):
        if nb_ is None: out.append((side,'arc without crossings')); continue
        other='under' if typ=='over' else 'over'
        if x[2]!=typ: out.append((side,'next crossing: strand passes the other way')); continue
        i,j=pos[(x[1],other)],pos[(nb_[1],other)]; adj=(abs(i-j)==1 or abs(i-j)==m-1)
        out.append((side,'next crossing passes the same way; '+('it and the last new crossing of the arc are neighbours on the other strand: a bigon (the two would cancel)' if adj else 'no bigon')))
    print(k,kind,len(arc),'new crossings;',out)
