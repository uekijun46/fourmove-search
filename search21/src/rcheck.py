#!/usr/bin/env python3
"""Checks a certificate of 4-moves and Reidemeister moves.  Pure Python, no packages, no numerical computation.
Diagram on the sphere: n crossings, darts 4c+i (c crossing, i slot; slots counterclockwise, strand 0-2 is under), adj = involution on darts.
Lines:  S n adj          start diagram
        M d1 d2 s        4-move: insert four half twists of sign s between the edges at the darts d1,d2 of one face
        R1 d / R2 d      Reidemeister I / II that removes the 1-gon / 2-gon at the dart d
        P s m t k n adj  re-routing: the arc that starts at s and passes over (or under) m crossings is replaced by the arc of the new diagram
                         that starts at t and passes over (or under) k crossings; the rest is the same
        I n adj          the same diagram with other names, possibly seen from the other side of the sphere"""
import sys
def nxt(a,d): p=a[d]; return p-p%4+(p+1)%4
def opp(d): return d^2
def faces(a):
    seen=set();out=[]
    for d in range(len(a)):
        if d not in seen:
            f=[];e=d
            while e not in seen: seen.add(e);f.append(e);e=nxt(a,e)
            out.append(f)
    return out
def valid(a):
    N=len(a)
    if N==0: return True
    if N%4 or any(not(0<=a[d]<N) or a[a[d]]!=d or a[d]==d for d in range(N)): return False
    d=0;k=0
    while True:
        d=opp(a[d]);k+=1
        if d==0: break
    return k==N//2 and len(faces(a))==N//4+2      # one component (hence connected), planar
def delete(a,rm,ends=()):
    """erase the crossings rm, joining opposite slots; ends = extra darts (>=len) that stay"""
    a=dict(enumerate(a)) if not isinstance(a,dict) else a
    b={}
    for d in a:
        if isinstance(d,int) and d//4 in rm: continue
        p=a[d];g=0
        while isinstance(p,int) and p//4 in rm: p=a[opp(p)];g+=1;assert g<=len(a)
        b[d]=p
    return b
def renumber(b):
    ids={c:k for k,c in enumerate(sorted({d//4 for d in b}))}
    f=lambda d:4*ids[d//4]+d%4
    a=[0]*len(b)
    for d,p in b.items(): a[f(d)]=f(p)
    return a
def match(a,b,d0,e0,back=False):
    """does d0->e0 extend to an isomorphism?  back: b is seen from behind (cyclic order reversed, over and under exchanged)"""
    m={};st=[(d0,e0)]
    while st:
        d,e=st.pop()
        if isinstance(d,str) or isinstance(e,str):
            if d!=e: return False
            continue
        if d in m:
            if m[d]!=e: return False
            continue
        if (d-e)%2!=(1 if back else 0): return False
        c,f=d-d%4,e-e%4
        for j in range(4):
            x=c+(d+j)%4;y=f+((e-j)%4 if back else (e+j)%4)
            if m.get(x,y)!=y: return False
            m[x]=y
        for j in range(4):
            x=c+(d+j)%4;st.append((a[x],b[m[x]]))
    return len(set(m.values()))==len(m) and len(m)
def iso(a,b):
    if len(a)!=len(b): return False
    if not a: return True
    return any(match(a,b,0,e,bk)==len(a) for bk in (False,True) for e in range(len(b)))
def cut(a,s,m):
    """erase an arc: it starts on the edge of the dart s, enters the crossing of s through s, and passes m crossings, always over or always under"""
    b=dict(enumerate(a))
    if m==0: P,Q=s,a[s];rm=set()
    else:
        rm=set();d=s;par=s%2
        for i in range(m):
            assert d%2==par and d//4 not in rm;rm.add(d//4);z=opp(d);d=a[z]
        P,Q=a[s],a[z];assert P!=z
    b['A']=P;b['B']=Q
    if m==0 or P!=Q: pass
    assert P!=Q
    b[P]='A';b[Q]='B'
    return delete(b,rm)
def insert4(a,d1,d2,s):
    assert any(d1 in f and d2 in f for f in faces(a)) and a[d1]!=d2 and d1!=d2
    n=len(a);b=list(a)+[None]*16;P,Q,R,S=a[d1],d1,a[d2],d2
    BL,BR,TR,TL=(0,1,2,3) if s>0 else (3,0,1,2)
    def J(x,y): b[x]=y;b[y]=x
    for t in range(3): J(n+4*t+TL,n+4*t+4+BL);J(n+4*t+TR,n+4*t+4+BR)
    J(n+BL,S);J(n+BR,P);J(n+12+TL,R);J(n+12+TR,Q)
    return b
def check(lines):
    cur=None;st=dict(M=0,R1=0,R2=0,P=0);top=0;start=None
    for ln in lines:
        w=ln.split()
        if not w: continue
        k=w[0];v=list(map(int,w[1:]))
        if k=='S': cur=v[1:];start=cur;assert len(cur)==4*v[0]
        elif k=='M': cur=insert4(cur,*v)
        elif k=='R1':
            d=v[0];p=cur[d];assert p//4==d//4 and (p-d)%2==1;cur=renumber(delete(cur,{d//4}))
        elif k=='R2':
            d=v[0];e=nxt(cur,d);assert nxt(cur,e)==d and d//4!=e//4 and d%2==cur[d]%2;cur=renumber(delete(cur,{d//4,e//4}))
        elif k=='P':
            s,m,t,q,n=v[:5];new=v[5:];assert len(new)==4*n and valid(new) and (m==0 or q==0 or s%2==t%2)
            x=cut(cur,s,m);y=cut(new,t,q)
            if q==0: ok=any(match(x,z,x['A'],z['A'])==len(x)-2 for z in (y,)) 
            else: ok=match(x,y,x['A'],y['A'])==len(x)-2
            assert ok and len(x)==len(y),'re-routing';cur=new
        elif k=='I': assert len(v)-1==4*v[0] and iso(cur,v[1:]);cur=v[1:]
        else: raise ValueError(k)
        assert valid(cur);top=max(top,len(cur)//4)
        if k in st: st[k]+=1
    return start,cur,st,top
if __name__=='__main__':
    for fn in sys.argv[1:]:
        a,b,st,top=check(open(fn));print('OK' ,fn,'start %d crossings, end %d crossings,'%(len(a)//4,len(b)//4),'4-moves %(M)d, RI %(R1)d, RII %(R2)d, re-routings %(P)d,'%st,'max crossings',top)
