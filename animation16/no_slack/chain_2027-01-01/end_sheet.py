"""end_sheet.py O RAW OUTPREFIX [parts]: the two ends of every arc move as the video shows them: for each arc, each end in the frame in
which the arc starts to move and in the frame in which it is laid (crops of the rendered frames, enlarged twice)"""
import sys, pickle, numpy as np, cv2
sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
O,RAW,OUT=sys.argv[1:4]; parts=[int(x) for x in sys.argv[4].split(',')] if len(sys.argv)>4 else list(range(1,17))
sys.argv=[sys.argv[0],O]
import render22 as RR, bclib as B, end_gap as EG
R2=RR.R; H=110
def crop(img,p):
    x,y=int(round(p[0])),int(round(p[1])); pad=cv2.copyMakeBorder(img,H,H,H,H,cv2.BORDER_CONSTANT,value=(255,255,255)); return cv2.resize(pad[y:y+2*H,x:x+2*H],None,fx=2,fy=2,interpolation=cv2.INTER_CUBIC)
rows=[]; gaps={(r[0],r[1]):r for r in EG.scan(O,RAW,parts)}
for k in parts:
    rec=RR.load(O,k); na=0
    for s in B.runs(rec):
        if not s[0].startswith('arc move'): continue
        st=[]; prev=None
        for f in range(s[1],s[2]):
            b=rec[f]; h=np.unpackbits(np.asarray(b['hl']))[:len(b['P'])].astype(bool) if b['hl'] is not None else None; key=None if h is None else (len(h),int(h.sum()))
            if key is not None and key!=prev: st.append(f)
            prev=key
        for i,f0 in enumerate(st):
            f1=(st[i+1] if i+1<len(st) else s[2])-1; na+=1; b=rec[f0]; P=b['P'].astype(float); h=np.unpackbits(np.asarray(b['hl']))[:len(P)].astype(bool); e=np.where(h!=np.roll(h,1))[0]
            if len(e)!=2: continue
            a_,b_=(e[0],e[1]) if h[e[0]] else (e[1],e[0]); ends=[P[a_],P[(b_-1)%len(P)]]; cam=R2.Camera(); cam.c,cam.s=b['c'],b['s']; px0=cam.T(np.array(ends))
            b1=rec[f1]; cam1=R2.Camera(); cam1.c,cam1.s=b1['c'],b1['s']; px1=cam1.T(np.array(ends))
            im0=RR.compose(RR.picture(rec[f0]),rec[f0],0)[:,:,:3]; im1=RR.compose(RR.picture(rec[f1]),rec[f1],0)[:,:,:3]
            row=np.hstack([crop(im0,px0[0]),crop(im1,px1[0]),crop(im0,px0[1]),crop(im1,px1[1])]); gp=gaps.get((k,na)); t=gp[3] if gp else ''
            cv2.putText(row,'part %d arc %d  %s  gaps %.2f / %.2f SP'%(k,na,t,gp[4] if gp else -1,gp[5] if gp else -1),(8,22),cv2.FONT_HERSHEY_SIMPLEX,0.6,(0,0,200),2); rows.append(((k,na),row))
for i in range(0,len(rows),6):
    cv2.imwrite('%s_%d.png'%(OUT,i//6),np.vstack([r for _,r in rows[i:i+6]])); print('%s_%d.png'%(OUT,i//6),[x for x,_ in rows[i:i+6]])
