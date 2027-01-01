import pickle, numpy as np, sys
sys.path.insert(0,'/home/claude/w16'); import fastgeom, render20 as X
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D,k,g0=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]); L=[len(pickle.load(open('%s/part_%02d.pkl'%(D,j),'rb'))) for j in range(k)]; R=pickle.load(open('%s/part_%02d.pkl'%(D,k),'rb')); i=g0-sum(L)
fig,ax=plt.subplots(2,3,figsize=(21,13)); cc=None
for c,t in enumerate((i-2,i,i+2)):
    r=R[t]; P=r['P'].astype(float); z=r['z'].astype(float); hl=X.mask(r['hl'],len(P)); P,z,(hl,_,_)=X.prepare(r,P,z,[hl,None,None],r['s']); I,T,J,U=fastgeom.intersections(P); m=hl[I]&hl[J]; Xs=P[I[m]]+T[m][:,None]*(np.roll(P,-1,0)[I[m]]-P[I[m]])
    print(t,'arc points',hl.sum(),'self crossings',m.sum(),np.round(Xs,3).tolist(), 'idx',I[m],J[m], 'first/last arc idx',np.nonzero(hl)[0][[0,-1]])
    for a,zoom in ((ax[0,c],False),(ax[1,c],True)):
        a.plot(*np.vstack([P,P[:1]]).T,'-',color='0.55',lw=0.8); q=P.copy(); q[~hl]=np.nan; a.plot(*q.T,'r.-',ms=3,lw=1.2); a.set_aspect('equal'); a.set_title(str(t))
        if zoom:
            c0=Xs[0] if m.any() else (cc if cc is not None else P[hl].mean(0)); cc=c0; w=0.06; a.set_xlim(c0[0]-w,c0[0]+w); a.set_ylim(c0[1]-w,c0[1]+w)
            if m.any(): a.plot(Xs[:,0],Xs[:,1],'bo',ms=18,mfc='none')

plt.tight_layout(); plt.savefig('/tmp/tight/own.png',dpi=50)
