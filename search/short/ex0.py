import sys, os; sys.path.insert(0,os.path.join(os.path.dirname(os.path.abspath(__file__)),'..','..'))
from check_moves import *

def dw(w):
    o=[]
    for g in w:
        j=abs(g); b=[2*j,2*j-1,2*j+1,2*j]; o+= b if g>0 else [-x for x in b]
    return o
