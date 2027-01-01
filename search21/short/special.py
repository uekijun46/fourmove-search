# N_K(w)=P(K;i,z) with w=iz : N_+ + N_- = w N_0.  x=w^2=-z^2
import sys, os; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,os.path.join(HERE,'..','..')]
from hom import *
import pickle
def g(l):
    a=list(map(int,l.split()[1:])); p=P(a); u=ati(p); c=conway(p)
    return {y//2:int(v)*(-1)**(y//2) for y,v in u.items()},{y//2:v for y,v in c.items()}
if __name__=='__main__':
    D=open('/home/claude/short/table_d.txt').read().splitlines(); N=open('/home/claude/short/table_n.txt').read().split()
    with Pool(2) as q: R=q.map(g,D,chunksize=200)
    pickle.dump(list(zip(N,[int(d.split()[0]) for d in D],R)),open('special.pkl','wb')); print(len(R))
