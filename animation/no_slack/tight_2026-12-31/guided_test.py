import sys, pickle, numpy as np, time
sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
import bclib as B, tight as TG, straight as W, guided as GD
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
plan=pickle.load(open('/tmp/tight/plan_wb_raw_10.pkl','rb')); g=plan['g']; Y=plan['states'][-1]; c0=plan['c0']
Rp=pickle.load(open('wm_raw/part_09.pkl','rb')); sp=B.runs(Rp); ta,tb=sp[-2][1],sp[-2][2]; _,mo=B.tidy_curves(Rp,ta,tb); f=Rp[mo[0]]; s0=(f['P'].astype(float)/g,f['z'].astype(float))
print('codes', TG.dg(*s0)[1]==c0, TG.dg(*Y)[1]==c0)
import os
cases=(('filter only',dict()),('tension .44 rep .06, 8 steps',dict(tidy=(0.44,0.06,8,2.7,0.0))),('same with angle force .5',dict(tidy=(0.44,0.06,8,2.7,0.5))),('filter; tension only where an angle is below 40',dict(tidy=(0.44,0.06,8,2.7,0.5),amin=40.0)))
fig,ax=plt.subplots(len(cases),6,figsize=(42,7.2*len(cases)))
for row,(tag,kw) in enumerate(cases):
    t0=time.time(); r=GD.guided(s0,Y,c0,N=24,sig=6.0,**kw)
    if r is None: print(tag,'no way'); continue
    st,pcs=r; L=[TG.even(s[0],0.25*GD.SP)[2]/GD.SP for s in st]; an=[GD.angle(s) for s in st]
    mid=[GD.angle(((a_+b_)/2,za)) for a_,b_,za in pcs]
    print(tag,'| states',len(st),'%.0f s'%(time.time()-t0),'| length',' '.join('%.0f'%x for x in L[::4]),'| smallest crossing angle of the states',' '.join('%.0f'%x for x in an),'| least %.0f (states), %.0f (middle of the steps)'%(min(an),min(mid)))
    rg=[GD.rough(GD.even_z(s_[0],s_[1],0.25*GD.SP)[0]) for s_ in st]; print('      total turning',' '.join('%.0f'%x for x in rg[::3]))
    for a,i_ in zip(ax[row],[0,5,10,13,18,len(st)-1]): P=st[i_][0]; a.plot(*np.vstack([P,P[:1]]).T,'k-',lw=1.3); a.set_aspect('equal'); a.set_title('%s: state %d of %d'%(tag,i_,len(st)-1),fontsize=11)
plt.tight_layout(); plt.savefig('/tmp/tight/guided_cmp.png',dpi=34)
