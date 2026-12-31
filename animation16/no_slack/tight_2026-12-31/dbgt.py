import sys,pickle,numpy as np
D,k=sys.argv[1],int(sys.argv[2]); sys.argv=['x',D,str(k)]; sys.path.insert(0,'/tmp/tight')
from anim_local import *
import anim_local as AL
T.gkeep(k); g=G[0]; F=pickle.load(open('%s/part_%02d.pkl'%(D,k),'rb'))
tid=[t for t,r in enumerate(F) if r['meta'][3][0][0]=='tidying']; a=[t for t in tid if t-1 not in tid][-1]; r0=F[a-1]
out_=[r for r in F[:a] if 'outline' in r][-1]['outline'][0]; act=np.asarray(out_,float)/g
P=r0['P'].astype(float); z=r0['z'].astype(float); print('frame',a-1,'points',len(P),'act',act.shape)
out,Ls=tighten(P/g,z,rep=REP,phases=((0.44,0.06,96),(1.3,0.13,640),(0.44,0.05,160)),wfun=AL.weights(act))
Q=[quality(o[0]*g,o[1],SP*g) for o in out]; print('dss',' '.join('%.1f'%q['dss'] for q in Q)); print('score',' '.join('%.2f'%q['score'] for q in Q))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
idx=[0,3,len(out)//3,2*len(out)//3,len(out)-1]; fig,ax=plt.subplots(1,5,figsize=(30,7))
for a_,i in zip(ax,idx):
    X=out[i][0]; a_.plot(*np.vstack([X,X[:1]]).T,'k-',lw=1); a_.plot(*act.T,'g.',ms=2); a_.set_aspect('equal'); w=Q[i]['where_dss']
    if w is not None: w=np.atleast_2d(w)/g; a_.plot(w[:,0],w[:,1],'ro',ms=14,mfc='none')
    a_.set_title('state %d dss %.2f'%(i,Q[i]['dss']))
plt.tight_layout(); plt.savefig(sys.argv[0]+'.png' if False else '/tmp/tight/dbgt_%d.png'%k,dpi=45)
pickle.dump((out,act,g),open('/tmp/tight/dbgt_%d.pkl'%k,'wb'))
