"""closest.py DIR PART: in every scene of the part, the smallest distance between two crossings, in SP (raw frames) and where"""
import sys,pickle,numpy as np
D,k=sys.argv[1],int(sys.argv[2]); sys.argv=['x',D,str(k)]; sys.path.insert(0,'/tmp/tight')
from anim_local import *
T.gkeep(k); g=G[0]; F=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb'))
def dmin(r):
    P=r['P'].astype(float); z=r['z'].astype(float); ex=extract(P,z); X={}
    for s_,c,kd,i,t in ex['passes']: X[c]=P[i]+t*(P[(i+1)%len(P)]-P[i])
    C=np.array(list(X.values()))
    if len(C)<2: return 9.0
    d=np.linalg.norm(C[:,None]-C[None],axis=2); np.fill_diagonal(d,1e9); return d.min()/(SP*g)
kind=[('tidying' if 'slack' in r['meta'][0][0] or 'room' in r['meta'][0][0] else 'arc' if 'arc' in r['meta'][0][0] else '4-move')+str(r['meta'][2]) for r in F]; out=[]; a=0
for i in range(1,len(F)+1):
    if i==len(F) or kind[i]!=kind[a]:
        if kind[a].startswith('tidying'): out.append(('after tidying',i-1,dmin(F[i-1])))
        elif kind[a].startswith('arc'): out.append(('arc laid',i-1,dmin(F[i-1])))
        a=i
print(D,' '.join('%s %.1f'%(n[:9],d) for n,i,d in out)); print(D,'smallest distance between crossings: arc laid %.1f SP, after a tidying %.1f SP'%(min(d for n,i,d in out if n=='arc laid'),min(d for n,i,d in out if n!='arc laid')))
