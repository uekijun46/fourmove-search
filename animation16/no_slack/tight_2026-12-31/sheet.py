import sys; sys.path.insert(0,'/home/claude/w16')
import render22 as X, cv2, numpy as np
D,k,a,b,n,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),sys.argv[6]; cols=int(sys.argv[7]) if len(sys.argv)>7 else 6
p=X.load(D,k); ims=[]
for i in np.linspace(a,b,n).round().astype(int):
    m=X.compose(X.picture(p[i]),p[i],1)[:, :1470 if cols>4 else 1920,:3].copy(); cv2.putText(m,str(i),(20,60),0,1.8,(0,120,0),4); ims.append(cv2.resize(m,None,fx=0.42,fy=0.42,interpolation=cv2.INTER_AREA))
rows=[np.hstack(ims[i:i+cols]) for i in range(0,n,cols)]; cv2.imwrite(out,np.vstack(rows))
