import pickle,sys,warnings; warnings.filterwarnings('ignore')
import os; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[os.path.join(HERE,'..','..'),os.path.join(HERE,'..','..','search21','short')]      # check_moves.py, hom.py
import snappy, spherogram, regina, re, cmath
from check_moves import *
L=[l.split() for l in open('ex16.txt')]; L=[(w[0],list(map(int,w[1:]))) for w in L if w]
C=pickle.load(open('chain16.pkl','rb'))
def link(B):
    n,adj=B[0],B[1]; X=[spherogram.Crossing(str(i)) for i in range(n)]; done=set()
    for (c,i),(d,j) in adj.items():
        if ((d,j),(c,i)) in done: continue
        X[c][i]=X[d][j]; done.add(((c,i),(d,j)))
    return spherogram.Link(X)
def ori(B,tw):
    """parallel or antiparallel at the crossings of the twist region: sign of the crossing against its handedness along the region"""
    n,adj=B[0],B[1]; d=(0,0); dirs={}
    while True:
        o=(d[0],(d[1]+2)%4); dirs[d]=-1; dirs[o]=1     # -1: enters here, 1: leaves here
        d=adj[o]
        if d==(0,0): break
    c=B[2].index(tw[0]); c2=B[2].index(tw[1])
    J=[j for j in range(4) if adj[(c,j)][0]==c2]        # two neighbouring slots that lead to the next crossing of the region
    assert len(J)==2,(J,)
    return 'par' if dirs[(c,J[0])]==dirs[(c,J[1])] else 'anti'
rows=[]
for i,s in enumerate(C['steps'],1):
    B,tw,k=s['twist']; K=link(B); M=K.exterior(); p=K.alexander_polynomial() if False else None
    typ=ori(B,tw); rl=regina.Link.fromPD(K.PD_code(min_strand_index=1)); h=str(rl.alexander()) if hasattr(rl,'alexander') else ''
    a=rl.alexander(); d=a.degree() if hasattr(a,'degree') else 0
    v=sum(int(str(a[j]))*(1j)**(j-d/2) for j in range(d+1)); v=round(v.real) if abs(v.imag)<1e-9 else v
    w1=sum(int(str(a[j])) for j in range(d+1)); v*=w1
    ids=[str(x) for x in M.identify()] if M.solution_type()=='all tetrahedra positively oriented' else []
    rows.append(dict(i=i,n=B[0],k=k,typ=typ,d=v,arcs=len(s['arcs']),vol=float(M.volume()),st=M.solution_type(),names=ids,arcn=[x[0][0] for x in s['arcs']]))
    print(rows[-1],flush=True)
pickle.dump(rows,open('rows16.pkl','wb'))
