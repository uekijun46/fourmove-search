import sys,pickle,numpy as np
sys.argv=['x','wpe9','10']; sys.path.insert(0,'/tmp/tight')
import anim_local as L
from anim_local import *
import tight as TG
F=pickle.load(open('wpe9/part_10.pkl','rb')); print(sorted(F[0].keys()))
T.gkeep(10); g=G[0]
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
ks=[k for k in range(1,len(F)) if F[k]['meta'][3][0][0]=='tidying' and (k+1==len(F) or F[k+1]['meta'][3][0][0]!='tidying')]; print(ks)
fig,ax=plt.subplots(2,len(ks),figsize=(5*len(ks),10))
for j,k in enumerate(ks):
    P=F[k]['P'].astype(float); z=F[k]['z'].astype(float); st=first(P/g,z); s2,info=L.smooth_all(st); print(k,info)
    ax[0,j].plot(*np.vstack([st[0],st[0][:1]]).T,'k',lw=1); ax[0,j].set_aspect('equal'); ax[0,j].set_title('frame %d'%k)
    ax[1,j].plot(*np.vstack([st[0],st[0][:1]]).T,color='0.75',lw=1); ax[1,j].plot(*np.vstack([s2[0],s2[0][:1]]).T,'k',lw=1); ax[1,j].set_aspect('equal'); ax[1,j].set_title(info[:40],fontsize=8)
fig.savefig('/tmp/tight/smooth_test_%s.png'%os.environ.get('SMOOTH','3'),dpi=60)
