import pickle, numpy as np, sys
sys.argv=['x','/tmp/tight/rev_tmp']; sys.path.insert(0,'/tmp/tight'); sys.path.insert(0,'/home/claude/w16')
import anim_local as L
from anim_local import A, extract, cumlen
import cv2
from scipy import ndimage
C=pickle.load(open('chain16.pkl','rb'))
def outer(P,z,D):
    """the labels (of the diagram D) of the crossings on the outer face of the picture"""
    ex=extract(P,z); S=cumlen(P)[0]; Q=np.vstack([P,P[:1]]); pos={}
    for p in ex['passes']:
        s=p[0]; i=min(int(np.searchsorted(S,s,'right'))-1,len(P)-1); t=(s-S[i])/max(S[i+1]-S[i],1e-12); pos.setdefault(p[1],[]).append((1-t)*Q[i]+t*Q[i+1])
    pos={c:np.mean(v,0) for c,v in pos.items()}
    lo,hi=P.min(0),P.max(0); sc=1400/(hi-lo).max(); pix=lambda X:((np.asarray(X)-lo)*sc+60).astype(np.int32)
    im=np.zeros((1520,1520),np.uint8); cv2.polylines(im,[pix(Q).reshape(-1,1,2)],True,255,1)
    lab,_=ndimage.label(im==0); out=ndimage.binary_dilation(lab==lab[0,0],iterations=6)
    on=[c for c,x in pos.items() if out[pix(x)[1],pix(x)[0]]]
    iso=A.isomorphism((ex['n'],ex['adj']),D); assert iso is not None
    f=(lambda d: iso(d)) if callable(iso) else (lambda d: iso[d]); lab=D[2]; g=(lambda i: lab(i)) if callable(lab) else (lambda i: lab[i])
    return sorted(g(f((c,0))[0]) for c in on)
if __name__=='__main__':
    runs=sys_runs=__import__('os').environ.get('RUNS','wm_raw wc_raw').split()
    for k in map(int,__import__('os').environ.get('PARTS','3 4 5').split()):
        st=C['steps'][k] if k<16 else None; D=(st['arcs'][0][0] if st['arcs'] else st['twist'][0]) if st else C['end']
        for run in runs:
            try:
                s=pickle.load(open(f'{run}/state_{k:02d}.pkl','rb')); print(run,'after part',k,': outer face',outer(np.asarray(s[0],float),np.asarray(s[1],float),D))
            except Exception as e: print(run,k,repr(e)[:100])
