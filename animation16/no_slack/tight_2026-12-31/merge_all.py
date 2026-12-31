"""merge_all.py FILE: for every two consecutive moves of FILE that are arc moves (P lines, or R2 lines that are not part of a 4-move),
is there one arc move from the diagram before the first to the diagram after the second?"""
import sys; sys.path.insert(0,'/home/claude/fourmove-search')
import check_moves as CM
fn=sys.argv[1]; lines=[l for l in open(fn)]; body=lines[1:]; cur=None; recs=[]; tw=0
for i,ln in enumerate(body):
    w=ln.split()
    if not w: continue
    k,v=w[0],list(map(int,w[1:])); before=cur; arc=False
    if k=='B': continue
    elif k=='S': cur=v[1:]
    elif k=='M': cur=CM.four_move(cur,*v); tw=4
    elif k=='R1': cur=CM.renumber(CM.delete(cur,{v[0]//4}))
    elif k=='R2': e=CM.nxt(cur,v[0]); cur=CM.renumber(CM.delete(cur,{v[0]//4,e//4})); arc=tw<=0; tw-=2      # (after M: the R2 moves of the 4-move; counted roughly by crossings)
    elif k=='P': cur=v[5:]; arc=True; tw=0
    elif k=='I': cur=v[1:]
    if k!='I': recs.append((i,k,before,cur,arc,v))
nM=0
for a,b in zip(recs,recs[1:]):
    if a[1]=='M': nM+=1
    if not (a[4] and b[4]): continue
    d0,d2=a[2],b[3]; n0,n2=len(d0)//4,len(d2)//4; found=None
    for m in range(1,9):
        q=n2-n0+m
        if q<0 or found: continue
        for s_ in range(len(d0)):
            try: x=CM.cut(d0,s_,m)
            except AssertionError: continue
            for t in range(len(d2) if d2 else 1):
                if m and q and s_%2!=t%2: continue
                try:
                    y=CM.cut(d2,t,q)
                    if len(x)==len(y) and CM.match(x,y,x['A'],y['A'])==len(x)-2: found=(s_,m,t,q); break
                except (AssertionError,Exception): continue
            if found: break
    print('after 4-move %d, lines %d (%s) and %d (%s), %d -> %d -> %d crossings:'%(nM,a[0]+2,a[1],b[0]+2,b[1],n0,len(a[3])//4,n2),'one arc move with %d -> %d crossings (darts %d, %d)'%(found[1],found[3],found[0],found[2]) if found else 'no single arc move')
