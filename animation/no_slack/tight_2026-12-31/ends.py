import pickle, numpy as np, sys
sys.path.insert(0,'/home/claude/w16'); sys.path.insert(0,'/tmp/tight'); import fastgeom, render20 as X
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D,k=sys.argv[1],int(sys.argv[2]); fr=list(map(int,sys.argv[4:])); R=pickle.load(open('%s/part_%02d.pkl'%(D,k),'rb')); g=float(open('%s/factor_%02d.txt'%(D,k)).read().replace('np.float64(','').replace(')','')); u=0.02*g
fig,ax=plt.subplots(len(fr),3,figsize=(21,7*len(fr)),squeeze=False)
for row,t in enumerate(fr):
    r=R[t]; P=r['P'].astype(float); hl=X.mask(r['hl'],len(P)); idx=np.nonzero(hl)[0]; I,T,J,U=fastgeom.intersections(P); Xs=P[I]+T[:,None]*(np.roll(P,-1,0)[I]-P[I])
    # ends of the arc (the mask may wrap)
    d=np.diff(np.r_[hl[-1],hl].astype(int)); a=int(np.nonzero(d==1)[0][0]); b=int((np.nonzero(d==-1)[0][0]-1)%len(P))
    for c,(ttl,ctr,w) in enumerate((('whole',P.mean(0),None),('start',P[a],5*u),('end',P[b],5*u))):
        ax_=ax[row,c]; ax_.plot(*np.vstack([P,P[:1]]).T,'-',color='0.5',lw=1); q=P.copy(); q[~hl]=np.nan; ax_.plot(*q.T,'r-',lw=1.6); ax_.plot(Xs[:,0],Xs[:,1],'k.',ms=6); ax_.set_aspect('equal'); ax_.set_title('%d %s (box 10 SP)'%(t,ttl))
        if w: ax_.set_xlim(ctr[0]-w,ctr[0]+w); ax_.set_ylim(ctr[1]-w,ctr[1]+w); ax_.add_patch(plt.Circle(ctr,1.3*u,fill=False,color='b',lw=0.8)); ax_.plot(*P[[a,b][c-1]],'bo',ms=6)
plt.tight_layout(); plt.savefig(sys.argv[3],dpi=42)
