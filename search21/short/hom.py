import sys, os; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','..'))      # check_moves.py is in the root directory
from check_moves import *
import regina
from collections import defaultdict
from multiprocessing import Pool
s=open(os.path.join(HERE,'par.py')).read(); a=s.index('def orient'); b=s.index('def types'); exec(s[a:b])
def P(a):                                    # HOMFLYPT as {(x,y):c}
    if not a: return {(0,0):1}
    t=str(regina.Link.fromPD(pd(a)).homflyAZ()).replace(' - ',' + -').split(' + '); c={}
    for m in t:
        m=m.strip(); sg=1
        if m[0]=='-': sg=-1; m=m[1:]
        co,x,y=1,0,0
        for w in m.split():
            if w[0]=='x': x=int(w[2:]) if '^' in w else 1
            elif w[0]=='y': y=int(w[2:]) if '^' in w else 1
            else: co=int(w)
        c[(x,y)]=c.get((x,y),0)+sg*co
    return c
def ati(p):
    c=defaultdict(int)
    for (x,y),v in p.items(): c[y]+=v*(-1)**(x//2)
    return {k:v for k,v in sorted(c.items()) if v}
def conway(p):
    c=defaultdict(int)
    for (x,y),v in p.items(): c[y]+=v
    return {k:v for k,v in sorted(c.items()) if v}
def f(l):
    a=list(map(int,l.split()[1:])); p=P(a); return ati(p),conway(p)
if __name__=='__main__':
    D=open('/home/claude/short/table_d.txt').read().splitlines(); N=open('/home/claude/short/table_n.txt').read().split()
    with Pool(2) as q: R=q.map(f,D,chunksize=200)
    tot=defaultdict(lambda:[0,0,0,0]); out=open('S.txt','w')
    for n,d,(u,c) in zip(N,D,R):
        k=int(d.split()[0]); m2=all(v%2==0 for y,v in c.items() if y); one=(u=={0:1}); t=tot[k]; t[0]+=1; t[1]+=m2; t[2]+=one; t[3]+=(c=={0:1})
        if one: assert m2
        if m2: out.write(f"{n} {int(one)} {int(c=={0:1})} {d}\n")
    for k in sorted(tot): print(k,'knots',tot[k][0],' Delta=1 mod2:',tot[k][1],' P(i,z)=1:',tot[k][2],' Delta=1:',tot[k][3])
    print([l.split()[:3] for l in open('S.txt') if int(l.split()[3])<=11 ])
    print('Delta=1',[l.split()[:2] for l in open('S.txt') if l.split()[2]=='1'][:40])
