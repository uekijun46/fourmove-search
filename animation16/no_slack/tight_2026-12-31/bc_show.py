import sys, pickle, numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
sys.path.insert(0,'/tmp/tight'); import bclib as B
W=sys.argv[1]; K=int(sys.argv[2]); out=sys.argv[3]
R=pickle.load(open(f'{W}/part_{K:02d}.pkl','rb')); seg=B.runs(R); print([(k,a,b) for k,a,b in seg])
Rp=pickle.load(open(f'{W}/part_{K-1:02d}.pkl','rb')); sp=B.runs(Rp); print('part',K-1,[(k,a,b) for k,a,b in sp])
pics=[('before the last tidying of part %d'%(K-1),Rp[sp[-2][1]]),('before the 4-move %d'%(K-1),Rp[sp[-1][1]])]
i=0
for k,a,b in seg:
    if k=='Reidemeister':
        for a2 in range(a,b,82): i+=1; pics.append(('arc move %d: before (red: the arc)'%i,R[a2])); pics.append(('arc move %d: after'%i,R[a2+81]))
    elif k=='tidying': pics.append(('after tidying (frame %d)'%(b-1),R[b-1]))
    elif '4-move' in k: pics.append(('4-move scene, first frame',R[a]))
n=len(pics); c=4; r=(n+c-1)//c; fig,ax=plt.subplots(r,c,figsize=(6.2*c,6.2*r)); ax=np.atleast_2d(ax)
for a_ in ax.flat: a_.axis('off')
for j,(t,f) in enumerate(pics):
    a_=ax.flat[j]; P=(f['P'].astype(float)-np.asarray(f['c']))*f['s']; Pc=np.vstack([P,P[:1]]); a_.plot(Pc[:,0],Pc[:,1],'k-',lw=1.1)
    if f.get('hl') is not None:
        m=np.unpackbits(f['hl'])[:len(P)].astype(bool)
        if m.any(): a_.plot(P[m,0],P[m,1],'r-',lw=2.2)
    a_.set_title(t,fontsize=11); a_.set_aspect('equal'); a_.set_xlim(-520,520); a_.set_ylim(-430,430)
plt.tight_layout(); plt.savefig(out,dpi=42)
