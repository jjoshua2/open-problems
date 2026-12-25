"""peak memory and time of the trusted part for a random strip with the block sizes of a real one: memtest.py prog.py scale what"""
import sys,types,time,resource,pickle; sys.path.insert(0,'/home/user/ss'); sys.path.insert(0,'/home/user/kag'); import numpy as np; PROG=sys.argv[1]; scale=float(sys.argv[2]); t0=time.time()
src=open(PROG).read(); m=types.ModuleType('prog'); exec(compile(src.replace("if __name__=='__main__': main()",''),PROG,'exec'),m.__dict__)
peak=lambda: resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6; say=lambda *a: print(*a,f'{time.time()-t0:.1f}s peak {peak():.2f} GB',flush=True)
import json; D=[{int(k):max(1,round(v*scale)) for k,v in d.items()} for d in json.load(open('/home/user/ss/run/sizes.json'))]; rng=np.random.default_rng(1); AL=[]
for y in range(len(D)):
    L,R=D[y-1],D[y]; a={}
    for k,mk in R.items():
        js=[j for j in (k-1,k+1) if j in L]; n=sum(L[j] for j in js); assert n>=mk,(y,k,n,mk); q=np.linalg.qr(rng.standard_normal((n,mk)))[0]; i=0
        for j in js: a[j,k]=q[i:i+L[j]]; i+=L[j]
    AL.append(a)
say('sizes',max(sum(d.values()) for d in D),D[-1],D[3]); S=m.Channel(AL,say); W=S.W; what=sys.argv[3]
if what=='12': key=[W*q+r for q in range(1,7) for r in (W-2,W-1)]
if what=='9': key=sorted([W*q+r for q in range(1,5) for r in (W-2,W-1)]+[W*3+W-3])
x,e=S.density(tuple(key)); say('density',what,'error %.1e'%e,'trace %.12f'%x.reshape([2]*(2*len(key))).trace(axis1=0,axis2=1).sum() if 0 else ''); np.save(sys.argv[4],x) if len(sys.argv)>4 else 0
