"""the shortest visible way from one picture of a diagram to another one: crossings go straight to their new places, as far as the diagram stays the same"""
import numpy as np
from tight import SP, dg, close
from geom import extract, cumlen, code, zprofile
def edges(P,z):
    ex=extract(P,z); ps=ex['passes']; S,_=cumlen(P); tot=S[-1]; Pc=np.vstack([P,P[:1]]); f=lambda s:np.stack([np.interp(s%tot,S,Pc[:,k]) for k in (0,1)],1); m=len(ps)
    E=[(ps[i][0],(ps[(i+1)%m][0]-ps[i][0])%tot) for i in range(m)]; pat=[]
    first={}; 
    for i,p in enumerate(ps): first.setdefault(p[1],[]).append(i)
    pat=[((first[p[1]][0]+first[p[1]][1]-2*i)%m,p[2]) for i,p in enumerate(ps)]; return f,E,pat,tot
def rigid(A,B):
    """B moved by a rotation and a translation so that it is as close as possible to A"""
    a,b=A.mean(0),B.mean(0); U,_,V=np.linalg.svd((B-b).T@(A-a)); D=np.diag([1,np.sign(np.linalg.det(U@V))]); return (B-b)@(U@D@V)+a
def pair(p,q):
    """the two curves with the same number of points, the crossings at the same indices"""
    (fa,Ea,pa,_),(fb,Eb,pb,_)=edges(*p),edges(*q); m=len(pa); best=None
    for r in range(m):
        if pa==pb[r:]+pb[:r]:
            X=np.vstack([fa(np.array([e[0] for e in Ea]))]); Y=fb(np.array([Eb[(i+r)%m][0] for i in range(m)])); d=((X-Y)**2).sum()
            if best is None or d<best[0]: best=(d,r)
    if best is None: return None
    r=best[1]; A,B=[],[]
    for i in range(m):
        ea,eb=Ea[i],Eb[(i+r)%m]; n=max(6,int(np.ceil(max(ea[1],eb[1])/(0.3*SP)))); t=(np.arange(n)+0.5)/n; A.append(fa(ea[0]+t*ea[1])); B.append(fb(eb[0]+t*eb[1]))
    return np.vstack(A),np.vstack(B)
def way(st,c0,depth=0,i=0,j=None):
    """a list of pieces (A, B, z): straight motions; st: the states of the tightening"""
    j=len(st)-1 if j is None else j; pr=pair(st[i],st[j])
    if pr is not None:
        A,B=pr; ea=extract(A,np.zeros(len(A))+1e-9) if False else None; ok=True; z=None
        ex=extract(*st[i]); za=height(A,st[i]); 
        if za is not None:
            dm=min(close(A,extract(A,za)),close(B,extract(B,za)) if dg(B,za)[1]==c0 else 0)
            for t in np.linspace(0,1,161):
                X=(1-t)*A+t*B; e=extract(X,za)
                if e['n']!=ex['n'] or code(e)!=c0 or (e['n']>1 and close(X,e)<0.6*dm): ok=False; break
            if ok: return [(A,B,za)]
    if j-i<=1: return [None]
    m=(i+j)//2; return way(st,c0,depth+1,i,m)+way(st,c0,depth+1,m,j)
def height(A,s):
    """heights for the points A of the same curve"""
    P,z=s; e=extract(P,z); e2=extract(A,np.zeros(len(A))+np.sin(np.arange(len(A)))*1e-6)
    if e2['n']!=e['n']: return None
    # the passes of A in order, matched by position
    from scipy.spatial import cKDTree
    D=np.roll(P,-1,0)-P; X={}
    for p in e['passes']: X.setdefault(p[1],P[p[3]]+p[4]*D[p[3]])
    DA=np.roll(A,-1,0)-A; tr=cKDTree(np.array([X[c] for c in sorted(X)])); lab=sorted(X); dirs={(p[1],p[2]):D[p[3]]/np.linalg.norm(D[p[3]]) for p in e['passes']}; ps=[]
    for p in e2['passes']:
        c=lab[int(tr.query(A[p[3]]+p[4]*DA[p[3]])[1])]; v=DA[p[3]]/np.linalg.norm(DA[p[3]]); k='over' if v@dirs[(c,'over')]>v@dirs[(c,'under')] else 'under'; ps.append((p[0],p[1],k)+tuple(p[3:]))
    z=zprofile(A,ps,e2['total']); return z
