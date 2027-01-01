"""A further check of the 21 moves (numerical, not a part of the proof).  The 4-moves are computed by insert_twist of fm.py, and the
knots of consecutive diagrams are compared by SnapPy (isometry of the exteriors) or, if this is not possible, by knot Floer homology."""
import pickle, sys, warnings; warnings.filterwarnings('ignore')
from fm import diag_to_link, insert_twist, ok_planar, faces
C=pickle.load(open(sys.argv[1] if len(sys.argv)>1 else 'chain21.pkl','rb'))
def hyp(D):
    if D[0]<2: return None
    M=diag_to_link(*D).exterior()
    for t in range(60):
        if M.solution_type()=='all tetrahedra positively oriented': return M
        M.randomize()
def same(X,Y):
    a,b=hyp(X),hyp(Y)
    if a and b:
        for t in range(30):
            try:
                if a.is_isometric_to(b): return 'isometry'
            except RuntimeError: pass
            a.randomize(); b.randomize()
        return 'NOT FOUND'
    h=[]
    for Z in (X,Y):
        if Z[0]: L=diag_to_link(*Z); L.simplify('global')            # HFK of the hfk program needs a diagram without a removable crossing
        h.append((sorted(L.knot_floer_homology()['ranks'].items()),) if Z[0] and len(L.crossings) else ([((0,0),1)],))
    m=[([((-A,-m2),r) for (A,m2),r in sorted(q[0])],) for q in h]
    neg=sorted(m[1][0])
    return 'HFK' if h[0]==h[1] else 'HFK (mirror)' if h[0][0]==neg else 'DIFFERENT'
cur=None; cnt={}
for i,s in enumerate(C['steps'],1):
    (n,adj,lab),tw,k=s['twist']; E=(n,adj); D=tuple(s['arcs'][0][0][:2]) if s['arcs'] else E
    if cur: r0=same(cur,D) if s['arcs'] else 'the same diagram' if (cur[0],cur[1])==D else same(cur,D)
    else: r0='start'
    r1=same(D,E) if s['arcs'] else '-'
    # the 4-move: insert 4 half twists between the two edges that leave the region at one end, with the sign that cancels
    c=[lab.index(l) for l in tw]; c0=c[0]; c1=c[1]; out=[j for j in range(4) if adj[(c0,j)][0]!=c1] if k<n or True else None
    if len(out)<2: out=[0,1]
    cand=[]
    for sg in (1,-1):
        for a in range(4):
            d1,d2=(c0,a),(c0,(a+1)%4)
            for f in faces(n,adj):
                for x in (d1,adj[d1]):
                    for y in (d2,adj[d2]):
                        if x in f and y in f and x!=y and adj[x]!=y and {a,(a+1)%4}<=set(out): cand.append((x,y,sg))
    F=tuple(s['end'][:2]); res=None
    for x,y,sg in cand:
        N=insert_twist(n,adj,x,y,sg,4); N=N[:2]
        if not ok_planar(*N): continue
        L=diag_to_link(*N); L.simplify('global')
        if len(L.crossings)>n: continue                         # the inserted half twists do not cancel
        from fm import link_to_diag
        S=link_to_diag(L) if len(L.crossings) else (0,{})
        res=same(S,F)
        if res not in('DIFFERENT','NOT FOUND'): break
    print(i,n,k,'| end->D',r0,'| D-E',r1,'| 4-move',res,flush=True); cnt[r1]=cnt.get(r1,0)+1; cnt['M '+str(res)]=cnt.get('M '+str(res),0)+1; cur=F
print('last',cur[0],cnt)
