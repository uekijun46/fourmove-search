from dbl import *
from cables import *
import pickle
def diag_cable(name, sign=+1):
    n,adj=link_to_diag(spherogram.Link(name))
    m,a=double_diagram(n,adj); ld=double_diagram.lane_dart
    c,s=0,0; d0,d1=ld(c,s,0),ld(c,s,1); e0={d0,a[d0]}; e1={d1,a[d1]}
    for f in faces(m,a):
        A=[x for x in f if x in e0]; B=[x for x in f if x in e1]
        if A and B:
            r=insert_twist(m,a,A[0],B[0],sign,1)
            assert len(diag_to_link(*r).link_components)==1
            return r
for nm in ['5_2','6_1','4_1','3_1']:
    r=diag_cable(nm); pickle.dump(r,open(f'dc_{nm}.pkl','wb'))
    L=diag_to_link(*r); print(nm,'cable diagram',r[0],'crossings; writhe of companion diagram',sum(c.sign for c in spherogram.Link(nm).crossings))
