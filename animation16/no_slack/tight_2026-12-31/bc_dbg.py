import sys; sys.argv=['x','wm_raw','wb','10']
src=open('/tmp/tight/backcalc.py').read(); src=src[:src.index("R = load(K); seg = runs(R)")]
exec(src)
R=load(K); seg=runs(R); pre=seg[:[i for i,s in enumerate(seg) if '4-move' in s[0]][0]]; arcs=[s for s in pre if s[0]!='tidying']; tids=[s for s in pre if s[0]=='tidying']; ST=[steps_of(R,a,b)[0] for _,a,b in tids]
import fastgeom
def xs(P):
    I,T,J,U=fastgeom.intersections(P); return len(I)//1, P[I]+T[:,None]*(np.roll(P,-1,0)[I]-P[I])
for i in (1,):
    a,b=arcs[i][1],arcs[i][2]
    for name,t in (('first',a),('last',b-1)):
        P=R[t]['P'].astype(float); z=R[t]['z'].astype(float); n0=TG.dg(P,z)[0]['n']; print(name,'frame',t,'crossings',n0, xs(P)[0])
        for u in range(i,len(ST)):
            P1=P.copy()
            for kk,(S,D) in enumerate(ST[u]):
                P1=carry(P1,[(S,D)]); n1=xs(P1)[0]
                if n1!=xs(P)[0]:
                    print('   tidying',u+1,'step',kk,'of',len(ST[u]),': intersections',n1,'max disp of step %.4f'%np.abs(D).max(),'dist to sites next %.4f'%cKDTree(S+D).query(P1)[0].max()); break
            else:
                print('   tidying',u+1,'ok; distance of the carried curve to the last frame of the tidying %.4f'%cKDTree(ST[u][-1][0]+ST[u][-1][1]).query(P1)[0].max()); P=P1; continue
            break
print('---- where')
t=arcs[1][2]-1; P=R[t]['P'].astype(float); n0,X0=xs(P); P1=P.copy()
for kk,(S,D) in enumerate(ST[1][:3]): P1=carry(P1,[(S,D)])
n1,X1=xs(P1); d=cKDTree(X0).query(X1)[0]; j=int(np.argmax(d)); c=X1[j]; print('new intersection at',np.round(c,4),'dist to old ones %.4f'%d[j])
I,T,J,U=fastgeom.intersections(P1); m=int(np.argmin(np.linalg.norm(P1[I]-c,axis=1))); print('indices',I[m],J[m],'of',len(P1),'hl',np.nonzero(X.mask(R[t]['hl'],len(P)))[0][[0,-1]])
S=ST[1][0][0]; print('sites near: distances', np.round(np.sort(np.linalg.norm(S-c,axis=1))[:6],4), 'site spacing %.4f'%np.median(np.linalg.norm(np.diff(S,axis=0),axis=1)))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
fig,ax=plt.subplots(1,2,figsize=(14,7))
for a_,Q,ttl in ((ax[0],P,'laid (frame)'),(ax[1],P1,'carried 3 steps')):
    a_.plot(*Q.T,'k.-',ms=3,lw=0.8); a_.plot(*S.T,'r.',ms=2); w=0.06; a_.set_xlim(c[0]-w,c[0]+w); a_.set_ylim(c[1]-w,c[1]+w); a_.set_aspect('equal'); a_.set_title(ttl)
plt.savefig('/tmp/tight/bc_dbg.png',dpi=50)
