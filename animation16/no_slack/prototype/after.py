import sys; sys.path.insert(0,'/home/claude/w16')
import render22 as X, cv2, numpy as np, pickle
def mask(r): return np.unpackbits(np.asarray(r['hl']))[:len(r['P'])].astype(bool)
D=sys.argv[1]; k=int(sys.argv[2]); F=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb')); n=len(F)
K=['T' if '弛み' in r['meta'][0][1] else ('A' if r.get('tint') is not None else 'o') for r in F]; runs=[]; i=0
while i<n:
    j=i
    while j+1<n and K[j+1]==K[i]: j+=1
    runs.append((K[i],i,j)); i=j+1
ims=[]; cols=int(sys.argv[4]) if len(sys.argv)>4 else 5
def pic(i):
    r=dict(F[i]); r.setdefault('mode','behind' if r.get('under') else 'front'); r.setdefault('done',9); r.setdefault('now',False)
    m=np.ascontiguousarray(X.picture(r)[:, :, :3])[:, :1470].copy(); cv2.putText(m,str(i),(20,60),0,1.8,(0,120,0),4); return cv2.resize(m,None,fx=0.42,fy=0.42,interpolation=cv2.INTER_AREA)
row1=[]; row2=[]; row3=[]
for kd,a,b in runs:
    if kd=='A':
        hs=[t for t in range(a,b+1) if F[t].get('hl') is not None and mask(F[t]).any()]; row1.append(pic(a+45)); row2.append(pic(hs[-1]-2))
    if kd=='T' and len(row3)<len(row2): row3.append(pic(b))
m=min(len(row1),len(row2),len(row3),cols); cv2.imwrite(sys.argv[3],np.vstack([np.hstack(row1[:m]),np.hstack(row2[:m]),np.hstack(row3[:m])]))
