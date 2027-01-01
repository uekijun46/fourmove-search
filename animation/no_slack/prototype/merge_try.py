import sys; sys.path.insert(0,'/home/claude/fourmove-search')
import check_moves as CM
fn='results/moves/fig8_2cable_16moves.txt'; lines=[l for l in open(fn)]; assert lines[0][0]=='K'
body=lines[1:]; cur=None; braid=None; recs=[]          # (index in body, kind, diagram before, values)
for i,ln in enumerate(body):
    w=ln.split()
    if not w: continue
    k,v=w[0],list(map(int,w[1:])); before=cur
    if k=='B': braid=CM.closure(v[0],v[1:]); continue
    elif k=='S': cur=v[1:]
    elif k=='M': cur=CM.four_move(cur,*v)
    elif k=='R1': cur=CM.renumber(CM.delete(cur,{v[0]//4}))
    elif k=='R2': e=CM.nxt(cur,v[0]); cur=CM.renumber(CM.delete(cur,{v[0]//4,e//4}))
    elif k=='P': cur=v[5:]
    elif k=='I': cur=v[1:]
    recs.append((i,k,before,v))
after={}; cur=None
P=[r for r in recs if r[1]=='P']; print('arc moves in the file',len(P),'4-moves',sum(r[1]=='M' for r in recs),'R2',sum(r[1]=='R2' for r in recs))
# the diagram after each record
for idx,(i_,k,before,v) in enumerate(recs): after[i_]=recs[idx+1][2] if idx+1<len(recs) else []
out=list(body); merged=[]
for idx,(ib,k,before,v) in enumerate(recs):
    if k!='R2': continue
    j=idx-1
    while j>=0 and recs[j][1]=='I': j-=1
    if j<0 or recs[j][1]!='P': continue
    ia,_,cur0,va=recs[j]; m1,q1=va[1],va[3]; new2=after[ib]; n2=len(new2)//4; found=None; mm,qq=m1+1,q1-1
    for s_ in range(len(cur0)):
        try: x=CM.cut(cur0,s_,mm)
        except AssertionError: continue
        for t in range(len(new2)):
            if mm and qq and s_%2!=t%2: continue
            try:
                y=CM.cut(new2,t,qq)
                if len(x)==len(y) and CM.match(x,y,x['A'],y['A'])==len(x)-2: found=(s_,mm,t,qq); break
            except AssertionError: continue
        if found: break
    nM=sum(r[1]=='M' for r in recs if r[0]<ia)
    print('before 4-move %d, lines %d and %d: arc with %d -> %d crossings, then R2:'%(nM+1,ia+2,ib+2,m1,q1), 'one move: arc with %d -> %d crossings (darts %d, %d)'%(found[1],found[3],found[0],found[2]) if found else 'no single arc move found')
    if found:
        s_,mm,t,qq=found; out[ib]='P %d %d %d %d %d %s\n'%(s_,mm,t,qq,n2,' '.join(map(str,new2)))
        for r in recs:
            if ia<=r[0]<ib: out[r[0]]=''
        merged.append((ia+2,ib+2))
open('/tmp/tight/fig8_2cable_16moves_merged.txt','w').write('K cable_4_1_-1_16moves_merged\n'+''.join(out)); print('merged pairs',merged)
