import sys,pickle,numpy as np
D,k=sys.argv[1],int(sys.argv[2]); sys.argv=['x',D,str(k)]; sys.path.insert(0,'/tmp/tight')
from anim_local import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
T.gkeep(k); g=G[0]; F=pickle.load(open('%s/part_%02d.pkl'%(D,k),'rb')); kd=[r['meta'][3][0][0] for r in F]
ends=[t for t in range(1,len(F)) if kd[t-1]=='tidying' and kd[t]!='tidying']; starts=[t for t in range(1,len(F)) if kd[t]=='tidying' and kd[t-1]!='tidying']
print('tidyings start',starts,'end',ends)
rows=[]
for a,b in zip(starts,ends):
    P=F[b]['P'].astype(float); r_,t_=turns(np.vstack([P,P[:3]]),g,1.0); i=int(np.argmax(t_)); c=r_[i]*g; print('after the tidying ending at',b,'sharpest turn within 1 SP: %.0f degrees at'%t_[i],np.round(c,3)); rows.append((a-1,b,c))
fig,ax=plt.subplots(len(rows),2,figsize=(10,5*len(rows)),squeeze=False)
for (a,b,c),axr in zip(rows,ax):
    for t,a_ in zip((a,b),axr):
        P=F[t]['P'].astype(float); a_.plot(*np.vstack([P,P[:1]]).T,'k.-',lw=1,ms=2); w=4*SP*g; a_.set_xlim(c[0]-w,c[0]+w); a_.set_ylim(c[1]-w,c[1]+w); a_.set_aspect('equal'); a_.set_title('%d (box 8 SP)'%t)
plt.tight_layout(); plt.savefig(sys.argv[0] if False else '/tmp/tight/curl_%d.png'%k,dpi=45)
