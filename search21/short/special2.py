import pickle; from collections import Counter
import sympy as sp
X=sp.symbols('x'); T=pickle.load(open('special.pkl','rb'))
ev=lambda u,x:sum(v*x**k for k,v in u.items())
bad=[0]*4; C=Counter(); vals=Counter(); d1=[]; one=Counter()
for nm,n,(u,c) in T:
    bad[0]+= ev(u,4)!=1
    bad[1]+= ev(u,2)!=(-1)**(c.get(1,0)%2)
    v1=ev(u,1); vals[v1]+=1
    m2=all(v%2==0 for k,v in c.items() if k)
    if m2:
        dg=max(u); p=[u.get(k,0)-(k==0) for k in range(dg,-1,-1)]
        q,r=sp.div(sp.Poly(p,X),sp.Poly(2*(X-1)*(X-2)*(X-4),X)); assert r==0; assert all(z.is_integer for z in q.all_coeffs()) or q==0
        C[str(sp.factor(q.as_expr()))]+=1
    if c=={0:1}: d1.append((nm,n,str(sp.factor(sp.Poly([u.get(k,0) for k in range(max(u),-1,-1)],X).as_expr()-1))))
print('w=2 fails',bad[0],' w=sqrt2 (Arf) fails',bad[1]); print('w=1 values',vals); print('quotients',C.most_common(12),len(C))
print('Delta=1:',len(d1)); print([d for d in d1 if d[1]<=12]); print(Counter(d[2] for d in d1).most_common(10))
