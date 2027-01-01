"""Test of the 4-moves of a certificate by the Alexander polynomial (Remark 4.3 of the paper).

For every move of results/fig8_2cable.json, let K be the knot before the move, K' the knot after it, and K'' the knot
with two half twists in the place of the four.  Kanenobu-Takioka (J. Knot Theory Ramifications 31 (2022), Cor. 3.3 and
Prop. 3.4 at t = 1): Alexander(K) + Alexander(K') = (t + 1/t) Alexander(K'') for a parallel move, and = 2 Alexander(K'')
for an antiparallel move (Conway normalization).  The script checks that exactly one identity holds for each move and
that the Alexander polynomial after the move equals that of the next diagram.  The polynomials are computed from knot
Floer homology (snappy), so this does not use Sage.

    python3 kt_identity.py            # prints one line per move and the list of types
"""
import json, sys, sympy as sp
import fm, certlib
t=sp.symbols('t')
def alex(n, adj):
    L=fm.diag_to_link(n, adj)
    h=L.knot_floer_homology()
    co={}
    for (a,m),r in h['ranks'].items():
        co[a]=co.get(a,0)+(1 if m%2==0 else -1)*r
    P=sp.expand(sum(c*t**a for a,c in co.items()))
    v=P.subs(t,1)
    assert abs(v)==1, P
    P=sp.expand(P*v)
    assert sp.simplify(P-P.subs(t,1/t))==0
    return P
c=json.load(open('results/fig8_2cable.json'))
z2=t-2+1/t
ok=True; kinds=[]
for k,s in enumerate(c['steps']):
    n,adj=certlib.dec(s['D'])
    d1,d2,sg=s['move']
    A0=alex(n,adj)
    n2,a2=fm.insert_twist(n,adj,tuple(d1),tuple(d2),sg,2)
    n4,a4=fm.insert_twist(n,adj,tuple(d1),tuple(d2),sg,4)
    comp2=len(fm.diag_to_link(n2,a2).link_components)
    A2=alex(n2,a2); A4=alex(n4,a4)
    par = sp.simplify(A0+A4-(2+z2)*A2)==0
    anti= sp.simplify(A0+A4-2*A2)==0
    # next diagram of the certificate
    if k+1<len(c['steps']):
        An=alex(*certlib.dec(c['steps'][k+1]['D']))
    else: An=sp.Integer(1)
    same = sp.simplify(An-A4)==0
    kinds.append('par' if par else ('anti' if anti else '??'))
    ok = ok and (par!=anti) and same and comp2==1
    print(k+1, n, n2, n4, 'K_0 components', comp2, 'par' if par else '', 'anti' if anti else '', 'Alexander(D_i\')==Alexander(D_{i+1}):', same)
print('all ok', ok, kinds.count('par'), kinds.count('anti'))
print(''.join('P' if x=='par' else 'A' for x in kinds))
