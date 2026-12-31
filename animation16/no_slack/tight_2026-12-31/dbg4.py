import sys,pickle,numpy as np
k=sys.argv[1]; sys.argv=['x','wpk','10']; sys.path.insert(0,'/tmp/tight')
import anim_local as L
from anim_local import *
import glob
P,z,B,Aft,kind,hl,g=pickle.load(open(glob.glob('wpk/arc_%s_*.pkl'%k)[0],'rb')); G[0]=g; A.LOGF=None
pl0=T._pe2(P,z,B,Aft,kind,hl); pl0['G']=g; raw=pl0['route'].copy(); rest0=pl0['rest'].copy(); old0=pl0['old'].copy()
pl=L.shape(dict(pl0),P,z,Aft); shp=pl['route'].copy()
ACTIVE[0]=np.vstack([pl['old'],pl['route']])/g; pl2=L._settle(dict(pl),Aft); stl=pl2['route'].copy()
ex=extract(P,z); print('gates',[ (round(float(gt['f0']),2),round(float(gt['f1']),2)) if isinstance(gt,dict) else gt for gt in pl0['plan']['gates']]); print(type(pl0['gates'][0]), pl0['gates'][0] if not isinstance(pl0['gates'][0],dict) else list(pl0['gates'][0].keys()))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,2,figsize=(18,9))
for a in ax:
    a.plot(*P.T,color='0.6',lw=.8); a.plot(*old0.T,'b',lw=2,label='old arc'); a.plot(*raw.T,'g--',lw=1,label='route of the planner'); a.plot(*shp.T,color='orange',lw=1.5,label='after shape'); a.plot(*stl.T,'r',lw=2,label='after settle'); a.set_aspect('equal')
    for s_,c,kd,i,t in ex['passes']:
        q=P[i]+t*(P[(i+1)%len(P)]-P[i])
        if kd=='over': a.plot(*q,'k.',ms=4)
    for gt in pl0['gates']:
        try: a.plot(*np.asarray(gt['p'] if isinstance(gt,dict) else gt).reshape(-1,2).T,'m*',ms=10)
        except Exception as e: pass
ax[0].legend(); e=old0[0]; w=14*SP*g; ax[1].set_xlim(e[0]-w,e[0]+w); ax[1].set_ylim(e[1]-w,e[1]+w); ax[1].set_title('start end of the arc, +-14 SP')
fig.savefig('/tmp/tight/dbg4_%s.png'%k,dpi=70)
