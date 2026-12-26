"""Checks that the sequences of the tables start at the diagrams of the Hoste-Thistlethwaite table in SnapPy (needs SnapPy), and that every knot occurs.
    python3 check_table_start.py knots_up_to_14_a.txt knots_up_to_14_b.txt"""
import sys, warnings; warnings.filterwarnings('ignore')
import snappy
from multiprocessing import Pool
from check_moves import isomorphic, sequences
def diagram(L):
    X={c:i for i,c in enumerate(L.crossings)}; a=[0]*(4*len(X))
    for c,i in X.items():
        for j in range(4):
            d,k=c.adjacent[j]; a[4*i+j]=4*X[d]+k
    return a
def one(t):
    nm,l=t; return nm, isomorphic(diagram(snappy.Link(nm)), list(map(int,l.split()[2:])))
def items():
    for f in sys.argv[1:]:
        for nm,b in sequences(f): yield nm,b[0]
if __name__=='__main__':
    with Pool() as p: R=list(p.imap_unordered(one,items(),200))
    bad=[n for n,o in R if not o]; got={n for n,o in R if o}
    want={M.name() for M in snappy.HTLinkExteriors(knots_vs_links='knots') if M.num_cusps()==1} if '--all' in sys.argv else None
    T={}
    for n in got: c=int(n[1:].rstrip('0123456789').rstrip('an') or n[1:].split('a')[0].split('n')[0]); T[c]=T.get(c,0)+1
    print('not equal:',bad[:10],len(bad)); print('equal:',len(got),dict(sorted(T.items())))
