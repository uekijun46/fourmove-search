"""Parallel and antiparallel 4-moves of a recorded sequence: orient(a) orients a diagram, types(file) gives the type of every 4-move.
(hom.py uses the functions between orient and types.)"""
import sys, os; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,os.path.join(HERE,'..','..'))      # check_moves.py is in the root directory
from check_moves import *
import regina, sympy as sp
def orient(a):
    ent=set(); d=0
    while True:
        ent.add(a[d]); d=opp(a[d])
        if d==0: break
    return ent                                   # darts by which the strand enters its crossing
def pd(a):
    lab={};d=0;k=1;ent=set()
    while True:
        lab[d]=lab[a[d]]=k; ent.add(a[d]); d=opp(a[d]); k+=1
        if d==0: break
    return [[lab[4*c+((0 if 4*c in ent else 2)+j)%4] for j in range(4)] for c in range(len(a)//4)]
def types(fn):
    cur=None; out=[]
    for ln in open(fn):
        w=ln.split()
        if not w or w[0] in 'BK': continue
        k,v=w[0],list(map(int,w[1:]))
        if k in 'SI': cur=v[1:]
        elif k=='M':
            e=orient(cur); d1,d2,s=v
            # both darts walk along the same face; same status = the strands run along the face in the same sense = antiparallel
            out.append('anti' if (d1 in e)==(d2 in e) else 'par'); cur=four_move(cur,*v)
        elif k=='R1': cur=renumber(delete(cur,{v[0]//4}))
        elif k=='R2': cur=renumber(delete(cur,{v[0]//4,nxt(cur,v[0])//4}))
        elif k=='P': cur=v[5:]
    return out
