from fm import *
# lane maps: slot -> (lane0, lane1) as ('u'|'o', index)
LANES={0:(('u',1),('u',0)),2:(('u',0),('u',1)),1:(('o',1),('o',0)),3:(('o',0),('o',1))}
def double_diagram(n,adj):
    X=lambda c,u,o: 4*c+2*u+o
    new={}
    def link(a,b): new[a]=b; new[b]=a
    ends={}   # (c,slot,lane) -> dart of the grid at that boundary
    for c in range(n):
        for u in (0,1):
            link((X(c,u,1),2),(X(c,u,0),0))
            ends[('u',c,u,'SW')]=(X(c,u,1),0); ends[('u',c,u,'NE')]=(X(c,u,0),2)
        for o in (0,1):
            link((X(c,0,o),3),(X(c,1,o),1))
            ends[('o',c,o,'SE')]=(X(c,0,o),1); ends[('o',c,o,'NW')]=(X(c,1,o),3)
    side={0:'SW',2:'NE',1:'SE',3:'NW'}
    def lane_dart(c,s,l):
        kind,idx=LANES[s][l]
        return ends[(kind,c,idx,side[s])]
    done=set()
    for (c,s),(d,t) in adj.items():
        if (c,s) in done: continue
        done.add((c,s)); done.add((d,t))
        for l in (0,1):
            link(lane_dart(c,s,l),lane_dart(d,t,1-l))
    double_diagram.lane_dart=lane_dart
    return 4*n,new
if __name__=='__main__':
    from cables import *
    n,adj=link_to_diag(spherogram.Link('4_1'))
    m,a=double_diagram(n,adj)
    L=diag_to_link(m,a); print('doubled 4_1:',m,'crossings, comps',len(L.link_components),'planar',ok_planar(m,a), 'linking', L.linking_matrix())
    # add one half twist between the two lanes: find a face of size 2 or any face containing both lanes of an edge
    for f in faces(m,a):
        for i in range(len(f)):
            for j in range(i+1,len(f)):
                r=insert_twist(m,a,f[i],f[j],+1,1)
                if r and len(diag_to_link(*r).link_components)==1:
                    K=diag_to_link(*r); M=K.exterior(); B=diag_to_link(*from_braid(cable(FIG8,1))).exterior()
                    print('candidate face size',len(f),'crossings',r[0],'covers equal to braid cable:',
                        all(sorted(str(C.homology()) for C in M.covers(k,cover_type='cyclic'))==sorted(str(C.homology()) for C in B.covers(k,cover_type='cyclic')) for k in (2,3,4,5,6)), 'vol', round(M.volume(),4))
                    import pickle; pickle.dump(r,open('fig8cable_alt.pkl','wb')); raise SystemExit
