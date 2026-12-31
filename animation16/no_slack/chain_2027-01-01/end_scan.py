"""end_scan.py O RAW [parts]: every arc move at its two ends: the distance from the end of the marked arc to the nearest crossing outside it,
and how far the strand turns at the end (within 1 SP on both sides) when the arc starts to move and when it has been laid"""
import pickle, numpy as np, sys
sys.path.insert(0,'/tmp/tight'); import bclib as B, end_gap as EG
from arc_ends import turn_at
SP=0.02
def scan(O, raw, parts):
    rows=[]; n0=0
    for k in range(18):
        R=pickle.load(open(f'{O}/part_{k:02d}.pkl','rb'))
        if k in parts:
            try: g=float(open(f'{raw}/factor_{k:02d}.txt').read().split()[0])
            except Exception: g=None
            na=0
            for s in B.runs(R):
                if not s[0].startswith('arc move'): continue
                st=[]; prev=None
                for f in range(s[1],s[2]):
                    b=R[f]; key=None if b['hl'] is None else (len(b['P']),int(np.unpackbits(np.asarray(b['hl']))[:len(b['P'])].sum()))
                    if key is not None and key!=prev: st.append(f)
                    prev=key
                for i,f0 in enumerate(st):
                    f1=(st[i+1] if i+1<len(st) else s[2])-1; na+=1; P=R[f0]['P'].astype(float); n=len(P); h=np.unpackbits(np.asarray(R[f0]['hl']))[:n].astype(bool); e=np.where(h!=np.roll(h,1))[0]
                    if len(e)!=2: continue
                    a,b_=(e[0],e[1]) if h[e[0]] else (e[1],e[0]); ends=[P[a],P[(b_-1)%n]]; S=np.r_[0,np.cumsum(np.linalg.norm(np.roll(P,-1,0)-P,axis=1))]; L=S[-1]
                    gg=g if g else np.median(np.diff(S))/(0.2168*SP); u=SP*gg
                    par=lambda q: S[int(q)%n]+(q-int(q))*(S[int(q)%n+1]-S[int(q)%n]); cr=np.array([par(q) for q in EG.crossings(P)]); sa=S[a]; sb=S[(b_-1)%n]
                    gap=(min((sa-c)%L for c in cr)/u,min((c-sb)%L for c in cr)/u)
                    def turn(Pf,pt):
                        j=int(np.argmin(np.linalg.norm(Pf-pt,axis=1))); m=len(Pf); return max(turn_at(Pf,(j+d)%m,1.0*u) for d in range(-5,6))
                    P1=R[f1]['P'].astype(float); t=(n0+f0)/30
                    rows.append(dict(k=k,na=na,f0=f0,f1=f1,t='%d:%02d'%(t//60,t%60),gap=gap,t0=(turn(P,ends[0]),turn(P,ends[1])),t1=(turn(P1,ends[0]),turn(P1,ends[1])),mode=R[f0]['mode']))
        n0+=len(R)
    return rows
if __name__=='__main__':
    parts=[int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else list(range(1,17)); rows=scan(sys.argv[1],sys.argv[2],parts)
    for r in rows:
        bad=min(r['gap'])<1.3 or max(r['t0']+r['t1'])>50
        print('part %2d arc %d (%s, %-6s): gap %5.2f / %5.2f SP;  turn before %3.0f / %3.0f,  laid %3.0f / %3.0f degrees%s'%(r['k'],r['na'],r['t'],r['mode'],*r['gap'],*r['t0'],*r['t1'],'   <--' if bad else ''))
    T0=[x for r in rows for x in r['t0']]; T1=[x for r in rows for x in r['t1']]; G_=[x for r in rows for x in r['gap']]
    print('ends: %d;  gap < 1.0 SP: %d, < 1.3 SP: %d;  turn before > 50: %d, > 35: %d;  turn laid > 50: %d, > 35: %d'%(len(G_),sum(x<1.0 for x in G_),sum(x<1.3 for x in G_),sum(x>50 for x in T0),sum(x>35 for x in T0),sum(x>50 for x in T1),sum(x>35 for x in T1)))
