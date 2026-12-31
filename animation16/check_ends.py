"""does the lift of the moving arc change a crossing of the diagram at the beginning or the end of a scene?"""
import pickle,numpy as np,fastgeom,render16 as X
n0=0; flips=0; sc=0; drawn=0
for k in range(18):
    p=pickle.load(open(f'f20/part_{k:02d}.pkl','rb')); key=None; ends=[]
    lab=lambda r:(r.get('mode'),r['meta'][0][1],r['meta'][2][1])
    for i,r in enumerate(p):
        if r.get('mode') in('front','behind') and r['hl'] is not None:
            if i==0 or lab(p[i-1])!=lab(r) or p[i-1]['hl'] is None: ends.append(i)
            if i==len(p)-1 or lab(p[i+1])!=lab(r) or p[i+1]['hl'] is None: ends.append(i)
    sc+=len(ends)//2
    for i in ends:
        r=p[i]; P=r['P'].astype(float); z=r['z'].astype(float); hl=X.mask(r['hl'],len(P))
        f=lambda P,z:(lambda I,T,J,U:sorted((round(float(P[a][0]+t*(P[(a+1)%len(P)][0]-P[a][0])),1),round(float(P[a][1]+t*(P[(a+1)%len(P)][1]-P[a][1])),1),a/len(P),c/len(P),(z[a]+t*(z[(a+1)%len(P)]-z[a]))>(z[c]+u*(z[(c+1)%len(P)]-z[c]))) for a,t,c,u in zip(I,T,J,U)))(*fastgeom.intersections(P))
        a=X.smooth_curve(P,z,[hl,None,None],r['s']); b=X.prepare(r,P,z,[hl,None,None],r['s'])
        A=f(a[0],a[1]); B=f(b[0],b[1])
        # match crossings by the order along the knot: over/under words
        w=lambda C:tuple(o for _,o in sorted([(q[2],q[4]) for q in C]+[(q[3],not q[4]) for q in C]))
        drawn+=1
        if w(A)!=w(B): flips+=1; print('part',k,'frame',n0+i,lab(r),'crossings',len(A),len(B),'words',''.join('o' if x else 'u' for x in w(A)),''.join('o' if x else 'u' for x in w(B)))
    n0+=len(p)
print('scenes',sc,'pictures',drawn,'changed',flips)
