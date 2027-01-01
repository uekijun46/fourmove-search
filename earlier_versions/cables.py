from fm import *
def double(word):
    out=[]
    for g in word:
        i=abs(g)
        blk=[2*i,2*i-1,2*i+1,2*i]
        out += blk if g>0 else [-x for x in reversed(blk)]
    return out
def cable(word,k):
    return double(word)+([1]*k if k>0 else [-1]*(-k))
def from_braid(w):
    L=spherogram.Link(braid_closure=w); return link_to_diag(L)
TREF=[1,1,1]; FIG8=[1,-2,1,-2]
