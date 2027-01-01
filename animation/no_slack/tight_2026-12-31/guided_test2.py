import sys, pickle, numpy as np, time, os
sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
import bclib as B, tight as TG, straight as W, guided as GD
plan=pickle.load(open('/tmp/tight/plan_wb_raw_10.pkl','rb')); g=plan['g']; Y=plan['states'][-1]; c0=plan['c0']
Rp=pickle.load(open('wm_raw/part_09.pkl','rb')); sp=B.runs(Rp); ta,tb=sp[-2][1],sp[-2][2]; _,mo=B.tidy_curves(Rp,ta,tb); f=Rp[mo[0]]; s0=(f['P'].astype(float)/g,f['z'].astype(float))
turn=lambda X: GD.rough(GD.even_z(X,np.zeros(len(X)),0.25*GD.SP)[0])
for tag,kw,st_ in (('sig 6, tighten below 40',dict(sig=6.0,tidy=(0.44,0.06,8,2.7,0.5),amin=40.0),2.5),('sig 3, tighten below 40',dict(sig=3.0,tidy=(0.44,0.06,8,2.7,0.5),amin=40.0),2.5),('sig 3, N 36',dict(N=36,sig=3.0,tidy=(0.44,0.06,8,2.7,0.5),amin=40.0),3.5)):
    t0=time.time(); r=GD.guided(s0,Y,c0,**kw)
    if r is None: print(tag,'no way'); continue
    st,pcs=r; print(tag,'| %d states, %.0f s'%(len(st),time.time()-t0)); print('   turning of the states', ' '.join('%.0f'%turn(s[0]) for s in st))
    ev=GD.even_path(st,c0,sig_t=st_)
    if ev is None: continue
    fr=[ev[j][0] for j in range(0,len(ev),2)]+[ev[-1][1]]
    print('   after: turning', ' '.join('%.0f'%turn(x) for x in fr[::2]), '| smallest crossing angle %.0f'%min(GD.angle((p[0],p[2])) for p in ev))
    pickle.dump((st,ev),open('/tmp/tight/even_%s.pkl'%tag.replace(' ','_').replace(',',''),'wb'))
