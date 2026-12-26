"""python3 sheet2.py WORK OUT.png N part [part ...]: N frames of each part, one row each"""
import sys, cv2, numpy as np, render21 as E
w,o,n=sys.argv[1],sys.argv[2],int(sys.argv[3]); R=[]
for k in map(int,sys.argv[4:]):
    rec=E.load(w,k); r=[]
    for t in np.linspace(0,len(rec)-1,n).astype(int):
        f=E.compose(E.picture(rec[t]),rec[t],1)[:,:,:3]; f=cv2.resize(f,(480,270),interpolation=cv2.INTER_AREA); cv2.putText(f,f'{k}:{t}',(6,14),0,.4,(200,80,0),1); r.append(f)
    R.append(np.hstack(r))
cv2.imwrite(o,np.vstack(R))
