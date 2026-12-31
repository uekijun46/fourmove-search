from hom import *
def dw(w):
    o=[]
    for g in w:
        j=abs(g); b=[2*j,2*j-1,2*j+1,2*j]; o+= b if g>0 else [-x for x in b]
    return o
B={'3_1':(2,[1,1,1]),'4_1':(3,[1,-2,1,-2]),'5_1':(2,[1]*5),'5_2':(3,[1,1,1,2,-1,2]),'6_1':(4,[1,1,2,-1,-3,2,-3]),'6_2':(3,[1,1,1,-2,1,-2]),'7_4?':(4,[1,1,2,-1,2,2,3,-2,3]),'8_3?':(5,[1,1,2,-1,-3,2,-3,-4,3,-4]),'KT-ish 11n34':None}
def cable(n,w,q):
    wr=sum(1 if g>0 else -1 for g in w); h=q-2*wr
    return closure(2*n,dw(w)+[1 if h>0 else -1]*abs(h))
for k,v in B.items():
    if not v: continue
    n,w=v; p=P(closure(n,w)); print(k,'conway',conway(p),'P(i)',ati(p))
    for q in (1,-1):
        p=P(cable(n,w,q)); print('   cable',q,'mod2 trivial',all(x%2==0 for y,x in conway(p).items() if y),'P(i,0)=',ati(p).get(0),'P(i)=1:',ati(p)=={0:1})
