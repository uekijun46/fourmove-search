import sys, pickle, numpy as np
sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
from anim_tight import SP; from quality import quality; import bclib as B
W=sys.argv[1]; g=float(open(W+'/factor_10.txt').read().split()[0]); R=pickle.load(open(W+'/part_10.pkl','rb'))
for s in B.runs(R):
    if 'idying' in s[0] and s[2]-s[1]>40:
        F=[R[f] for f in range(s[1],s[2])]
        from scipy.spatial import cKDTree
        def dn(P,m=6):
            Q=np.vstack([P,P[:1]]); t=np.arange(len(P)*m)/m; k=t.astype(int); f=(t-k)[:,None]; return Q[k]*(1-f)+Q[k+1]*f
        nd=lambda A,Bq: cKDTree(dn(Bq)).query(dn(A,2))[0]/g/SP
        st=[nd(F[k+1]['P'],F[k]['P']).mean() for k in range(len(F)-1)]; path=sum(st); net=nd(F[-1]['P'],F[0]['P']).mean()
        L=[np.linalg.norm(np.roll(f['P'],-1,0)-f['P'],axis=1).sum()/g/SP for f in F]
        q=[quality(np.asarray(f['P'],float),np.asarray(f['z'],float),SP*g)['dss'] for f in F[::3]]
        print(W.split('/')[-1],'frames',len(F),'room min %.2f; mean way of the curve %.1f SP, straight %.1f SP, ratio %.2f; length %.0f, least %.0f, end %.0f'%(min(q),path,net,path/net,L[0],min(L),L[-1])); break
