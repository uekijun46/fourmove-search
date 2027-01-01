import sys,pickle,numpy as np
k=int(sys.argv[1]); sys.argv=['x','wpw','10']; sys.path.insert(0,'/tmp/tight')
import anim_local as L
from anim_local import *
P,z,B,Aft,kind,hl,g=pickle.load(open('wpw/plan_%02d.pkl'%k,'rb')); G[0]=g; A.LOGF=None
pl=T._pe2(P,z,B,Aft,kind,hl); pl['G']=g; pl=L.shape(pl,P,z,Aft)
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
res=[('as planned',pl['old'],pl['route'],pl['rest'])]
for ka,kb in ((1,0),(0,1),(2,0),(0,2)):
    for fl,ten in ((0.8,0.35),(0.5,0.35)):
        os.environ['WFLOOR']=str(fl)
        r=L.widen(pl,Aft,ka,kb)
        if isinstance(r,str): print(ka,kb,r); break
        print(ka,kb,fl,'lifted %.0f laid %.0f whole %.0f turn %.0f q %.2f rounds %d'%(r['lift'],r['laid'],r['Lt'],r['tn'],r['q'],r['nb'])); res.append(('%d+%d floor %.1f'%(ka,kb,fl),r['upd']['old'],r['upd']['route'],r['upd']['rest']))
fig,ax=plt.subplots(1,len(res),figsize=(8*len(res),8)); ax=np.atleast_1d(ax)
for a_,(nm,o,r,rs) in zip(ax,res):
    a_.plot(*rs.T,color='0.6',lw=.8); a_.plot(*o.T,'b',lw=2); a_.plot(*r.T,'r',lw=2); a_.set_aspect('equal'); a_.set_title(nm)
fig.savefig('/tmp/tight/dbgw_%d.png'%k,dpi=55)
