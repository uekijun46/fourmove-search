"""over and under in every frame, on the curve as it is drawn (after smoothing and lift):
 (1) the arc that moves is over (behind: under) at every crossing with another strand;
 (2) the crossings of the other strands with each other, in their order along the knot, stay the same while an arc moves;
 (3) all other frames without a cut or a crossing change show the diagram before or after the step (check16.py): here the frames with neither are listed"""
import sys, pickle, numpy as np, fastgeom, render20 as X, collections
D=sys.argv[1]; n0=0; bad=collections.OrderedDict(); bb=collections.OrderedDict(); loops=collections.OrderedDict(); tot=near=0
def add(d,key,v): d.setdefault(key,[]).append(v)
for k in range(18):
    p=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb')); prev=None; pk=None
    for i,r in enumerate(p):
        key=(k,r['meta'][0][1],r['meta'][2][1].split('\u3000')[0],r.get('mode'))
        if r.get('mode') in ('front','behind') and r['hl'] is not None:
            P=r['P'].astype(float); z=r['z'].astype(float); hl=X.mask(r['hl'],len(P)); P,z,(hl,_,_)=X.prepare(r,P,z,[hl,None,None],r['s'])
            I,T,J,U=fastgeom.intersections(P)
            if (hl[I]&hl[J]).any(): add(loops,key,n0+i)
            zI=z[I]+T*(np.roll(z,-1)[I]-z[I]); zJ=z[J]+U*(np.roll(z,-1)[J]-z[J]); s=1 if r['mode']=='front' else -1
            m=hl[I]!=hl[J]; d=np.where(hl[I],zI-zJ,zJ-zI)*s; tot+=m.sum()
            if (m&(d<=0.02)).any(): add(bad,key,n0+i)
            b=~hl[I]&~hl[J]; st=int(np.nonzero(hl)[0][0]) if hl.any() and not hl.all() else 0
            if hl.any() and not hl.all():                          # start just behind the arc
                h=np.nonzero(hl&~np.roll(hl,-1))[0]; st=int(h[0])+1
            n=len(P); ev=[]
            for q,(a,t,c,u,x,y) in enumerate(zip(I[b],T[b],J[b],U[b],zI[b],zJ[b])): ev+=[((a+t-st)%n,q,x>y),((c+u-st)%n,q,y>x)]
            ev.sort(); num={}; sig=tuple((num.setdefault(q,len(num)),o) for _,q,o in ev)
            hk=(key,)
            if pk==hk and prev is not None and sig!=prev: add(bb,key,(n0+i,len(prev)//2,len(sig)//2))
            prev=sig; pk=hk
        else: prev=None
    n0+=len(p)
print('crossings of moving arcs:',tot); print('wrong:',{a:(len(v),v[0],v[-1]) for a,v in bad.items()}); print('own crossings:',{a:(len(v),v[0],v[-1]) for a,v in loops.items()})
print('changes among the other strands:'); [print(a,v[:8]) for a,v in bb.items()]
