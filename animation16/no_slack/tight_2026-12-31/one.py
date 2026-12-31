import sys,time,pickle,numpy as np; sys.path.insert(0,'/tmp/tight'); from tight import *
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D=sys.argv[2]; J=[tuple(map(int,x.split(':'))) for x in sys.argv[3:]]
f,a=plt.subplots(2,len(J),figsize=(6*len(J),12),squeeze=False)
for c,(k,i) in enumerate(J):
    r=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb'))[i]; t=time.time(); o,L=tighten(r['P'].astype(float),r['z'].astype(float)); print(k,i,'batches',len(L),'length %.0f -> %.0f SP'%(L[0]/SP,L[-1]/SP),'%.0f s'%(time.time()-t),flush=True)
    for x,(P,z) in zip(a[:,c],(o[0],o[-1])): x.plot(*np.vstack([P,P[:1]]).T,'k',lw=1.8); x.set_aspect('equal'); x.axis('off')
plt.tight_layout(); plt.savefig(sys.argv[1],dpi=60)
