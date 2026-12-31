import sys,pickle,numpy as np
D,k=sys.argv[1],int(sys.argv[2]); sys.argv=['x',D,str(k)]; sys.path.insert(0,'/tmp/tight')
from anim_local import *
import anim_local as AL
T.gkeep(k); g=G[0]; F=pickle.load(open('%s/part_%02d.pkl'%(D,k),'rb'))
tid=[t for t,r in enumerate(F) if r['meta'][3][0][0]=='tidying']; a=[t for t in tid if t-1 not in tid][-1]; r0=F[a-1]
out_=[r for r in F[:a] if 'outline' in r][-1]['outline'][0]; act=np.asarray(out_,float)/g
P=r0['P'].astype(float); z=r0['z'].astype(float); A.say=print
out,Ls=AL.local_states(P/g,z,act); Q=[quality(o[0]*g,o[1],SP*g) for o in out]; print('states',len(out),'dss %.2f -> %.2f'%(Q[0]['dss'],Q[-1]['dss']),'score %.2f -> %.2f'%(Q[0]['score'],Q[-1]['score']))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,2,figsize=(16,8))
for a_,i in zip(ax,(0,len(out)-1)):
    X=out[i][0]; a_.plot(*np.vstack([X,X[:1]]).T,'k-',lw=1); a_.plot(*act.T,'g.',ms=2); a_.set_aspect('equal')
plt.tight_layout(); plt.savefig('/tmp/tight/dbgt2_%d.png'%k,dpi=45)
