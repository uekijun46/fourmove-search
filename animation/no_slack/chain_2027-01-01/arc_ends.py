"""arc_ends.py O [O2]: how far the strand turns (within 1 SP on both sides) at the two ends of each arc in the frame in which the arc starts to move"""
import pickle, numpy as np, sys
sys.path.insert(0,'/tmp/tight'); import bclib as B
SP=0.02
def turn_at(P, i, w):
    n=len(P); d=np.linalg.norm(np.roll(P,-1,0)-P,axis=1)
    def walk(i,sgn):
        s=0; j=i
        while s<w:
            j=(j+sgn)%n; s+=d[j if sgn<0 else (j-1)%n]
        return j
    a=walk(i,-1); b=walk(i,1); v1=P[i]-P[a]; v2=P[b]-P[i]
    return float(np.degrees(np.arccos(np.clip(v1@v2/np.linalg.norm(v1)/np.linalg.norm(v2),-1,1))))
def rows(O, raw):
    out={}
    for k in range(3,17):
        g=float(open(f'{raw}/factor_{k:02d}.txt').read().split()[0]); R=pickle.load(open(f'{O}/part_{k:02d}.pkl','rb')); na=0
        for s in B.runs(R):
            if not s[0].startswith('arc move'): continue
            prev=None
            for f in range(s[1],s[2]):
                hl=R[f]['hl']
                if hl is None: prev=None; continue
                h=np.unpackbits(np.asarray(hl))[:len(R[f]['P'])].astype(bool); key=(len(h),int(h.sum()))
                if prev is None or key!=prev:
                    e=np.where(h!=np.roll(h,1))[0]
                    if len(e)==2:
                        P=R[f]['P']; n=len(P); t=[max(turn_at(P,int((i+d)%n),1.0*SP*g) for d in range(-4,5)) for i in e]; na+=1; out[(k,na)]=max(t)
                prev=key
    return out
if __name__=="__main__":
  a=rows(sys.argv[1],sys.argv[2]); b=rows(sys.argv[3],sys.argv[4]) if len(sys.argv)>3 else None
  for key in sorted(a):
      print('part %2d arc %d: %3.0f'%(key+(a[key],)) + ('  ->  %3.0f'%b[key] if b and key in b else '') + ('   <--' if (b[key] if b and key in b else a[key])>50 else ''))
  if b: print('arcs with more than 50 degrees: %d -> %d;  more than 40: %d -> %d'%(sum(v>50 for v in a.values()),sum(v>50 for v in b.values()),sum(v>40 for v in a.values()),sum(v>40 for v in b.values())))
