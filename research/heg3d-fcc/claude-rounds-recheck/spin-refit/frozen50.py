"""frozen.py STATE.npz TAG SEED SECONDS : fresh chains of frozen trained numbers. 128 walkers: 64 from the settled chains of the parent (before any training), 64 with spins reshuffled at random among those positions. 15 warm-up blocks of 10 drift, 10 plain and 20 swap tries, then one energy per block until SECONDS of measuring or 4,096 samples. Saved after every block."""
import sys,os,time,json,numpy as np
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
f,tag,seed,sec=sys.argv[1],sys.argv[2],int(sys.argv[3]),float(sys.argv[4]); s=np.load(f,allow_pickle=True); inst=json.loads(str(s['instance'])); p={k[2:]:np.asarray(s[k],float) for k in s.files if k[:2]=='p_'}; n=274; u=137; rs=float(inst['params']['rs']); E=Engine(inst,p,'double'); W=128; G=64; r=np.random.default_rng(seed); T0=time.time(); ck=f'runs/frz_{tag}.npz'
sd=lambda:int(r.integers(2**62)); x=np.load(f'runs/swap_{int(rs)}.ck.npz')['x'][r.permutation(128)].copy()
for w in range(G,W): q=x[w].reshape(n,3); x[w]=q[r.permutation(n)].ravel()
la=E.run(p,x)[0]; ta=.009*rs**2; e=[]; t1=None
x[G:],_,_=E.sample(p,x[G:],1e-4*rs**2,60,sd(),drift=0)
se=lambda q:q.std(ddof=1)/len(q)**.5
k=0
while True:
    x,_,a=E.sample(p,x,ta,10,sd()); x,la,b=E.sample(p,x,ta/8,10,sd(),drift=0); w=np.arange(W); c=0
    for t in range(20):
        i,j=r.integers(u,size=W),u+r.integers(n-u,size=W); y=x.reshape(W,n,3).copy(); y[w,i],y[w,j]=y[w,j].copy(),y[w,i].copy(); y=y.reshape(W,-1); l=E.run(p,y)[0]; ok=np.log(r.random(W))<2*(l-la); x[ok]=y[ok]; la[ok]=l[ok]; c+=ok.mean()/20
    k+=1
    if k<=15:
        ta*=np.exp(a-.6)
        if k%5==0: print(f'warm-up {k} log|psi| {np.median(la[:G]):.1f} {np.median(la[G:]):.1f} acc {a:.2f} swap {c:.2f} t {time.time()-T0:.0f}',flush=True)
        t1=time.time(); continue
    e.append(E.energy(p,x)[0]/n*1e6); q=np.array(e); m=q.mean(0); np.savez(ck,e=q,x=x,seed=seed)
    print(f'{q.size} samples {m.mean():.2f} +- {se(m):.2f} | {m[:G].mean():.2f} {m[G:].mean():.2f} +- {se(m[G:]):.2f} spread {q.std():.1f} range {q.min():.0f} {q.max():.0f} t {time.time()-T0:.0f}',flush=True)
    if time.time()-t1>sec or q.size>=4096 or time.strftime('%d%H%M',time.gmtime())>='310215': break  # clock limit set at 00:31Z, before training ended
