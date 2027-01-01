"""Layouts of E_1..E_21 for the figures: (P, z, intervals of the two strands of the twist region)."""
import sys, pickle, warnings; warnings.filterwarnings('ignore'); sys.argv=['x','w']
import os; HERE=os.path.dirname(os.path.abspath(__file__)); ROOT=os.path.join(HERE,'..','..','earlier_versions'); ANIM=os.path.join(ROOT,'animation_second_sequence')
sys.path[:0]=[ANIM,ROOT]; os.chdir(ROOT)      # chain_frames.pkl is read from earlier_versions/
import numpy as np
import anim21 as T, ribbon as rb
from relax2 import relax2
from geom import extract
C=pickle.load(open(os.path.join(ANIM,'chain21.pkl'),'rb'))
def one(k):
    B,tw,kk=C['steps'][k]['twist']; best=None
    P0,z0=T.A.geom_from(B)
    for st in (520,):
        _,(P,z)=relax2(P0,z0,steps=st,sp=T.SP,tension=0.3); assert T.A.iso_ok(P,z,B)
        ex,ra,rb_,_=rb.strands(P,z,B,tw); ps=ex['passes']; m=len(ps); iv=[]
        for r in (ra,rb_):
            f=(r[1]-r[0])%m==1; a,b=(r[0],r[-1]) if f else (r[-1],r[0]); iv.append((ps[a][0],ps[b][0]))
        out=T.outer_bigon(P,z,B,tw)
    print('geom',k+1,B[0],kk,'outer' if out else '',flush=True); return P,z,iv
if __name__=='__main__':
    pickle.dump([one(k) for k in range(21)],open(os.path.join(HERE,'geoms21.pkl'),'wb'))
