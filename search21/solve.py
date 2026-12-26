import subprocess,random,sys,os,glob,time
part,T=int(sys.argv[1]),float(sys.argv[2]); names=sorted(os.path.basename(f)[:-4] for f in glob.glob('st/*.txt') if '4_1' not in f); hard=['cable_T2_7_15','cable_T2_7_13']
rng=random.Random(part); best={}; end=time.time()+T; n=0
while time.time()<end:
    nm=rng.choice(names) if rng.random()<.6 else rng.choice(hard+['cable_T2_5_11','cable_T2_5_9','T5_7'])
    o=dict(mink=rng.choice([2,2,2,1]),rel=rng.choice([2,3,4,5]),cap=43,B=rng.choice([.5,1,1.5,2]),C=rng.choice([0,.1,.2,.4,.7,1]),R=rng.choice([0,.5,1,2]),RC=rng.choice([0,0,1,2]),sl=1,time=40 if nm in hard else 12,mem=1.5,goal=14,seed=rng.randrange(10**6),log=999)
    p=f'out/{part}'
    for e in ('.path','.pool'):
        if os.path.exists(p+e): os.remove(p+e)
    subprocess.run(['./night',f'st/{nm}.txt',p]+[f'{k}={v}' for k,v in o.items()],stdout=subprocess.DEVNULL); n+=1
    if not os.path.exists(p+'.path'): continue
    r=subprocess.run(['./fin',p+'.path',f'st/{nm}.txt',p+'.cert'],capture_output=True,text=True)
    if r.returncode: print(nm,'fin',r.returncode,r.stderr[:80]); continue
    q=tuple(map(int,r.stdout.split()))
    if nm not in best or q<best[nm]:
        best[nm]=q; os.replace(p+'.cert',f'out/{nm}.{part}.cert'); print(nm,q,{k:o[k] for k in('mink','rel','B','C','R','RC')},flush=True)
print(n,'runs',best)
