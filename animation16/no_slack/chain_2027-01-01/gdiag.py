import sys, os, pickle, numpy as np, time
plan=sys.argv[1]; sys.argv=['x','/tmp/tight/rev_tmp']; sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
import anim_local as L
from anim_local import A, G, SP, first, quality, extract
import guided as GD, straight as W, tight as TG
B=pickle.load(open(plan,'rb')); G[0]=B['g']; g=G[0]; Q,Y=B['states'][0],B['states'][-1]; s0=first(*Q); c0=W.dg(*s0)[1]
q=lambda s: quality(s[0]*g,s[1],SP*g)
print('Q: dss %.2f dcc %.2f; Y: dss %.2f dcc %.2f'%(q(s0)['dss'],q(s0)['dcc'],q(Y)['dss'],q(Y)['dcc']))
pr=W.pair(s0,Y); A_,B_=pr; d=np.linalg.norm(B_-A_,axis=1)/SP; print('paired points: way median %.1f, 90%% %.1f, max %.1f SP; mean shift %s SP'%(np.median(d),np.percentile(d,90),d.max(),np.round((B_-A_).mean(0)/SP,1)))
X=s0; frac=0.0; N=24
while frac<1-1e-9:
    al=min(1.0,(1.0/N)/max(1e-9,1-frac)); ok=False
    for h in range(12):
        A_,B_=W.pair(X,Y); za=W.height(A_,X); cand=(A_+al*(B_-A_),za) if za is not None else None
        same=cand is not None and TG.dg(*cand)[1]==c0; pc=W.way([X,cand],c0) if same else [None]
        if None not in pc: ok=True; break
        why='no height' if za is None else ('another diagram' if not same else 'no straight way'); al/=2
    if not ok:
        print('stuck at %.0f %%: last reason: %s; X: dss %.2f dcc %.2f score %.2f'%(100*frac,why,q(X)['dss'],q(X)['dcc'],q(X)['score']))
        # where: the crossings of cand that are not in X
        if cand is not None:
            ex0,ex1=extract(X[0]*g,X[1]),extract(cand[0]*g,cand[1]); print('   crossings', ex0['n'], '->', ex1['n'])
        pickle.dump((X,Y,c0,g),open('/tmp/tight/chain/stuck.pkl','wb')); break
    frac=frac+al*(1-frac)
    sm,a_=GD.smooth(cand,c0,3.0)
    if a_>0 and None not in W.way([X,sm],c0): cand=sm
    X=cand
else: print('reached')
