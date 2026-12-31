from hom import *
from ex0 import dw
def wd(n,w,t,cl=1):
    """twisted Whitehead double: doubled closed braid, t full twists w.r.t. the preferred framing, clasp"""
    wr=sum(1 if g>0 else -1 for g in w); h=2*(t-wr); W=dw(w)+[1 if h>0 else -1]*abs(h)
    a=closure(2*n,W); m=len(W)
    # edge above the last letter on strands 1,2: find top ends of positions 0 and 1 by recomputing
    top=[None]*(2*n); first=[None]*(2*n)
    for c,g in enumerate(W):
        j=abs(g)-1; BR,TR,TL,BL=(0,1,2,3) if g>0 else (1,2,3,0)
        for s,b in ((j,BL),(j+1,BR)):
            if first[s] is None: first[s]=4*c+b
        top[j],top[j+1]=4*c+TL,4*c+TR
    b=a+[None]*8; N=4*m; c1={'BL':N,'BR':N+1,'TR':N+2,'TL':N+3}; c2={'BL':N+4,'BR':N+5,'TR':N+6,'TL':N+7}
    if cl<0: r=lambda c,o:{k:o+(v-o+1)%4 for k,v in c.items()}; c1,c2=r(c1,N),r(c2,N+4)
    def J(x,y): b[x]=y;b[y]=x
    p1,q1=top[0],top[1]; p,q=a[p1],a[q1]          # bottom ends p1,q1 (below), top ends p,q (above)
    J(p,c1['TL']);J(q,c2['TR']);J(p1,c1['BL']);J(q1,c2['BR']);J(c1['BR'],c2['BL']);J(c1['TR'],c2['TL'])
    assert valid(b),'invalid'; return b
B={'U':(2,[1]),'3_1':(2,[1,1,1]),'4_1':(3,[1,-2,1,-2]),'5_2':(3,[1,1,1,2,-1,2])}
if __name__=='__main__':
    for k,(n,w) in B.items():
        for t in (0,1,2,-2,3):
            for cl in (1,-1):
                try:
                    a=wd(n,w,t,cl); p=P(a); print(k,'t',t,'clasp',cl,'cr',len(a)//4,'conway',conway(p),'P(i)',ati(p))
                    if k in('3_1','4_1') and t in(0,2): open(f'wh_{k}_{t}_{cl}.txt','w').write(f"D({k},{t},{cl}) 1 0 {len(a)//4} {' '.join(map(str,a))}\n")
                except Exception as e: print(k,t,cl,repr(e))
