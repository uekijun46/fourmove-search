import sys; sys.path.insert(0,'/home/claude/w16')
import render22 as X, cv2, numpy as np, pickle
D,k,a,b,n,out=sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),sys.argv[6]; cols=int(sys.argv[7]) if len(sys.argv)>7 else 6
p=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb')); ims=[]
for i in np.linspace(a,min(b,len(p)-1),n).round().astype(int):
    r=dict(p[i]); r.setdefault('mode','behind' if r.get('under') else 'front'); r.setdefault('done',16); r.setdefault('now',False)
    m=np.ascontiguousarray(X.picture(r)[:, :, :3]); m=m[:, :1470].copy() if m.shape[1]>1470 else m; cv2.putText(m,str(i),(20,60),0,1.8,(0,120,0),4); cv2.putText(m,r['meta'][1][1][:40] if False else '',(20,100),0,1,(0,0,0),2); ims.append(cv2.resize(m,None,fx=0.42,fy=0.42,interpolation=cv2.INTER_AREA))
rows=[np.hstack(ims[i:i+cols]) for i in range(0,n,cols)]; cv2.imwrite(out,np.vstack(rows)); print(len(p),'frames')
