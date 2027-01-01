import pickle,sys
t=0
for k in range(18):
    F=pickle.load(open(f'/home/claude/w16/{sys.argv[1]}/part_{k:02d}.pkl','rb')); I=[i for i,r in enumerate(F) if r['meta'][0][0].startswith(f'Move {k}  ')]; x=(t+(I[0] if I else 0))/30; print(k,len(F),I[:1],I[-1:],'start %d:%05.2f move %d:%05.2f'%(t//1800,(t/30)%60,x//60,x%60)); t+=len(F)
print(t,t/30)
