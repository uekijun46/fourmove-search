"""closures of braids as slot adjacencies; the words of the starting diagrams"""
def closure(n, word):
    """crossing: slots counterclockwise, 0-2 under; sigma_j positive: the strand from bottom left to top right is over"""
    a=[None]*(4*len(word)); top=[None]*n; bot=[None]*n
    def J(x,y): a[x]=y; a[y]=x
    for c,g in enumerate(word):
        j=abs(g)-1; BR,TR,TL,BL=(0,1,2,3) if g>0 else (1,2,3,0)
        for s,b in ((j,BL),(j+1,BR)):
            if top[s] is None: bot[s]=4*c+b
            else: J(top[s],4*c+b)
        top[j],top[j+1]=4*c+TL,4*c+TR
    for s in range(n): J(top[s],bot[s])
    return a
def double(word):
    out=[]
    for g in word:
        j=abs(g); w=[2*j,2*j-1,2*j+1,2*j]; out+=w if g>0 else [-x for x in w]
    return out
W={'cable_4_1_-1':(6,double([-1,2,-1,2])+[-1])}
for n in (3,5,7):
    for k in (1,-1): W['cable_T2_%d_%d'%(n,2*n+k)]=(4,double([1]*n)+[k])
for p,q in ((4,5),(4,7),(4,9),(4,11),(5,6),(5,7)): W['T%d_%d'%(p,q)]=(p,list(range(1,p))*q)
if __name__=='__main__':
    import os,sys; sys.path.insert(0,'.'); import rcheck
    os.makedirs('st',exist_ok=True)
    for k,(n,w) in W.items():
        a=closure(n,w); assert rcheck.valid(a); open('st/%s.txt'%k,'w').write(' '.join(map(str,[len(a)//4]+a))+' '+k+'\n'); print(k,n,len(w))
