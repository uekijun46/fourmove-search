import sys,pickle,numpy as np; sys.path.insert(0,'/home/claude/w16')
import render20 as X, render2 as R, cv2, cairocffi as cairo
def pic(P,z,w=430,h=430):
    surf,ctx=R.new_frame(); cam=R.Camera(area=(40,40,900,900)); lo,hi=P.min(0),P.max(0); cam.c,cam.s=(lo+hi)/2,min(860/(hi[0]-lo[0]),860/(hi[1]-lo[1]))
    P2,z2,m=X.smooth_curve(P,z,[None,None,None],cam.s); X._ns['draw_state'](ctx,cam,P2,z2,hl=None,cut=None,halo_extra=12.0); X._ns['fade_unders'](ctx,cam,P2,z2,hl=None,cut=None,gap=8.5)
    return cv2.resize(X.arr(surf)[0:940,0:940,:3],(w,h),interpolation=cv2.INTER_AREA)
def first(D,k):
    F=pickle.load(open(f'{D}/part_{k:02d}.pkl','rb')); i=next(i for i,r in enumerate(F) if r['meta'][0][0].startswith(f'Move {k}  ')); return F[max(i-1,0)]
ks=list(map(int,sys.argv[1].split(','))); rows=[]
for D in ('w16a','wv2.7'):
    rows.append(np.hstack([cv2.putText(pic(*(lambda r:(r['P'].astype(float),r['z'].astype(float)))(first(D,k))).copy(),str(k),(8,34),0,1.1,(0,120,0),3) for k in ks]))
cv2.imwrite(sys.argv[2],np.vstack(rows))
