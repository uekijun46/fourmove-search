import sys, pickle, json
from fm import *
name,start,path=pickle.load(open(sys.argv[1],'rb'))
out={"knot":name,"convention":"PD codes (KnotTheory convention, as produced by spherogram). Step i: apply one 4-move (insert 4 half twists of sign s between the two edges, which share a face) to diagram D_i; the result is isotopic to D_{i+1}. The last move yields the unknot.","steps":[]}
for i,(D,mv) in enumerate(path):
    L=diag_to_link(*D)
    out["steps"].append({"i":i,"crossings":D[0],"PD":[list(x) for x in L.PD_code()],"move":{"dart1":list(mv[0]),"dart2":list(mv[1]),"sign":mv[2]}})
json.dump(out,open(sys.argv[2],'w'),indent=1)
print("wrote",sys.argv[2],len(path),"steps")
