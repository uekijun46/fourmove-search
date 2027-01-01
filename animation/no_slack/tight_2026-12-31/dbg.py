import sys,pickle,numpy as np
sys.argv=['x','wpi','10']; sys.path.insert(0,'/tmp/tight')
import anim_local as L
from anim_local import *
C=pickle.load(open('chain16.pkl','rb')); P,z,c,s,j=pickle.load(open('wp/state_09.pkl','rb')); T.gkeep(10); g=G[0]
st=C['steps'][9]; fr=st['arcs']; nxt=(fr[0][0],fr[0][1],fr[0][2],fr[1][0]); A.LOGF=None
for nm,(Pp,zp) in (('P',(P,z)),('first',(lambda t:(t[0]*g,t[1]))(first(P/g,z)))):
    res=L.laid(Pp,zp,nxt); pl,fin=res; r_,tn=L.turns(pl['route'],g); print(nm,'max turn',tn.max(), 'len',ln(pl['route'])/g/SP, len(Pp))
