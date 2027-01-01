"""end_gap.py O RAW [parts]: for each arc move, in the frame in which the arc starts to move, the distance along the strand from each end of
the marked arc to the nearest crossing outside the arc (in SP), and to the nearest crossing inside the arc"""
import pickle, numpy as np, sys
sys.path.insert(0,'/tmp/tight'); import bclib as B
SP=0.02
def crossings(P):
    """parameters (index+fraction) of all self-crossings of the closed polyline"""
    n=len(P); A_=P; Bp=np.roll(P,-1,0); d=Bp-A_
    out=[]
    for i in range(n):
        r=d[i]; q=A_-A_[i]; den=r[0]*d[:,1]-r[1]*d[:,0]
        with np.errstate(divide='ignore',invalid='ignore'):
            t=(q[:,0]*d[:,1]-q[:,1]*d[:,0])/den; u=(q[:,0]*r[1]-q[:,1]*r[0])/den
        ok=(np.abs(den)>1e-15)&(t>=0)&(t<1)&(u>=0)&(u<1); ok[[i,(i+1)%n,(i-1)%n]]=False
        out+= [i+float(t[j]) for j in np.where(ok)[0]]
    return np.array(sorted(out))
def scan(O, raw, parts):
    rows=[]
    for k in parts:
        try: g=float(open(f'{raw}/factor_{k:02d}.txt').read().split()[0])
        except Exception: g=1.0
        R=pickle.load(open(f'{O}/part_{k:02d}.pkl','rb')); na=0; n0=sum(len(pickle.load(open(f'{O}/part_{j:02d}.pkl','rb'))) for j in range(k))
        for s in B.runs(R):
            if not s[0].startswith('arc move'): continue
            prev=None
            for f in range(s[1],s[2]):
                hl=R[f]['hl']; P=R[f]['P']
                if hl is None: prev=None; continue
                h=np.unpackbits(np.asarray(hl))[:len(P)].astype(bool); key=(len(h),int(h.sum()))
                if prev is None or key!=prev:
                    e=np.where(h!=np.roll(h,1))[0]
                    if len(e)==2:
                        n=len(P); S=np.r_[0,np.cumsum(np.linalg.norm(np.roll(P,-1,0)-P,axis=1))]; L=S[-1]; par=lambda u: S[int(u)%n]+(u-int(u))*(S[int(u)%n+1]-S[int(u)%n]); cr=np.array([par(u) for u in crossings(P)])
                        a,b=(e[0],e[1]) if h[e[0]] else (e[1],e[0])       # arc = points a..b-1
                        sa=S[a]; sb=S[(b-1)%n]; out_a=min((sa-c)%L for c in cr); out_b=min((c-sb)%L for c in cr); La=(sb-sa)%L
                        ins=[(c-sa)%L for c in cr if (c-sa)%L<La]; in_a=min(ins) if ins else La; in_b=La-max(ins) if ins else La
                        u=SP*g; na+=1; t=(n0+f)/30; rows.append((k,na,f,'%d:%02d'%(t//60,t%60),out_a/u,out_b/u,in_a/u,in_b/u,La/u,R[f]['mode']))
                prev=key
    return rows
if __name__=='__main__':
    parts=[int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else range(1,17)
    for r in scan(sys.argv[1],sys.argv[2],parts):
        print('part %2d arc %d (frame %4d, %s): outside %.2f / %.2f SP, inside %.2f / %.2f SP, arc %.0f SP, %s%s'%(r+('   <--' if min(r[4],r[5])<0.8 else '',)))
