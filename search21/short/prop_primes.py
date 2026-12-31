# test of the algebraic step of the proposition for a prime p: V Seifert matrix with Delta = 1 mod p.
# find a basis of F_p^{2g}, symplectic for V-V^T, with theta(.,x)=0 as in the proof.
import random, itertools, sympy as sp
t=sp.symbols('t')
def alex(V): 
    n=V.shape[0]; return sp.Poly(sp.expand((V-t*V.T).det(method='berkowitz')),t)
def ok(V,p):
    g=V.shape[0]//2; d=alex(V)-sp.Poly(t**g,t); return all(c%p==0 for c in d.all_coeffs())
def rnd(g,p):
    # random block-triangular matrix mod p, then a random symplectic change of basis over Z, then + p*symmetric
    n=2*g; V=sp.zeros(n,n)
    for i in range(g):
        V[2*i,2*i+1]=1
        V[2*i+1,2*i+1]=random.randint(-2,2)
        for j in range(i):   # x_j kills everything after it; only y_j pairs with later basis elements
            for b in (2*i,2*i+1):
                a=random.randint(-2,2); V[2*j+1,b]=a; V[b,2*j+1]=a
    J=V-V.T
    for _ in range(6*g):
        v=sp.Matrix([random.randint(-1,1) for _ in range(n)])
        T=sp.eye(n)+v*(v.T*J)     # transvection, preserves J
        assert T.T*J*T==J
        V=(T.T*V*T)
    S=sp.zeros(n,n)
    for i in range(n):
        for j in range(i+1): S[i,j]=S[j,i]=random.randint(-2,2)
    return V+p*S,J
def algo(V,J,p):
    n=V.shape[0]; W=[sp.eye(n)[:,i] for i in range(n)]; out=[]
    f=lambda M,a,b:int((a.T*M*b)[0])%p
    while W:
        m=len(W); A=sp.Matrix(m,m,lambda i,j:f(V,W[i],W[j]))
        x=None
        for c in itertools.product(range(p),repeat=m):
            if any(c) and all(sum(int(A[i,j])*c[j] for j in range(m))%p==0 for i in range(m)):
                x=sum((c[j]*W[j] for j in range(m)),sp.zeros(n,1)).applyfunc(lambda a:a%p);break
        if x is None: return False
        y=next(w for w in W if f(J,x,w)); inv=pow(f(J,x,y),-1,p); y=(inv*y).applyfunc(lambda a:a%p)
        assert f(V,x,y)==1 and f(V,y,x)==0
        N=[]
        for w in W:
            u=(w-f(J,x,w)*y+f(J,y,w)*x).applyfunc(lambda a:a%p)
            assert f(J,x,u)==0==f(J,y,u) and f(V,x,u)==0==f(V,u,x); N.append(u)
        M=sp.Matrix.hstack(*N); # basis of span mod p
        B=[];rows=[]
        for u in N:
            r=[int(a) for a in u]
            for (pv,q) in rows:
                k=r[pv]; r=[(a-k*b)%p for a,b in zip(r,q)]
            pv=next((i for i,a in enumerate(r) if a),None)
            if pv is None: continue
            iv=pow(r[pv],-1,p); rows.append((pv,[a*iv%p for a in r])); B.append(u)
        assert len(B)==m-2; W=B; out+=[x,y]
    return True
random.seed(1)
for p in (2,3,5):
    for g in (1,2,3 if p==2 else 2):
        c=0
        for _ in range(15):
            V,J=rnd(g,p); assert ok(V,p); assert algo(V,J,p); c+=1
        print(p,g,c,'ok')
