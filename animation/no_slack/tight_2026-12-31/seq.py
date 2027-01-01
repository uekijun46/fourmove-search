import pickle, numpy as np, matplotlib, sys; matplotlib.use('Agg'); import matplotlib.pyplot as plt
D,k=sys.argv[1],int(sys.argv[2]); fr=list(map(int,sys.argv[4:])); R=pickle.load(open('%s/part_%02d.pkl'%(D,k),'rb'))
lo=np.min([R[t]['P'].min(0) for t in fr],axis=0); hi=np.max([R[t]['P'].max(0) for t in fr],axis=0); n=len(fr); c=min(n,5); r=(n+c-1)//c
fig,ax=plt.subplots(r,c,figsize=(4.4*c,4.4*r*(hi[1]-lo[1])/(hi[0]-lo[0])+0.4*r),squeeze=False)
for a,t in zip(ax.flat,fr):
    P=R[t]['P'].astype(float); z=R[t]['z']; Q=np.vstack([P,P[:1]]); a.plot(*Q.T,'-',color='0.25',lw=0.9)
    hl=R[t]['hl']
    if hl is not None and len(hl)==len(P) and np.any(hl): a.plot(*P[np.asarray(hl,bool)].T,'r.',ms=2)
    a.set_aspect('equal'); a.set_title('%d %s'%(t,R[t]['meta'][3][0][0]),fontsize=9); a.set_xlim(lo[0]-.02,hi[0]+.02); a.set_ylim(lo[1]-.02,hi[1]+.02); a.axis('off')
plt.tight_layout(); plt.savefig(sys.argv[3],dpi=55)
