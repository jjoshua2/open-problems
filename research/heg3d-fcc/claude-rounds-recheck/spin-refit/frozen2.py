"""frozen2.py TAG STATE.npz SEED2 END : goes on from the last positions of frozen.py with the same frozen numbers, all samples kept, until END (ddHHMM, UTC); the limit moved with the pause time, not with the result. Also D of the last positions."""
import sys,os
src=open('frozen.py').read(); tag,f,seed,end=sys.argv[1:5]
import time,json,numpy as np
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
s=np.load(f,allow_pickle=True); inst=json.loads(str(s['instance'])); p={k[2:]:np.asarray(s[k],float) for k in s.files if k[:2]=='p_'}; n,u,W,G=274,137,128,64; E=Engine(inst,p,'double'); z=np.load(f'runs/frz_{tag}.npz'); x,e=z['x'],list(z['e']); ta=float(s['tau']); r=np.random.default_rng(int(seed)); sd=lambda:int(r.integers(2**62)); se=lambda q:q.std(ddof=1)/len(q)**.5; w=np.arange(W)
from Dv import D
rs=float(inst['params']['rs']); d=D(x,u,n,rs); print(f'D after the first part {d[:G].mean():.1f} {d[G:].mean():.1f} +- {se(d[G:]):.1f}',flush=True)
while time.strftime('%d%H%M',time.gmtime())<end and len(e)*W<4096:
    x,_,a=E.sample(p,x,ta,10,sd()); x,la,b=E.sample(p,x,ta/8,10,sd(),drift=0)
    for t in range(20):
        i,j=r.integers(u,size=W),u+r.integers(n-u,size=W); y=x.reshape(W,n,3).copy(); y[w,i],y[w,j]=y[w,j].copy(),y[w,i].copy(); y=y.reshape(W,-1); l=E.run(p,y)[0]; ok=np.log(r.random(W))<2*(l-la); x[ok]=y[ok]; la[ok]=l[ok]
    e.append(E.energy(p,x)[0]/n*1e6); q=np.array(e); m=q.mean(0); np.savez(f'runs/frz_{tag}_all.npz',e=q,x=x); print(f'{q.size} samples {m.mean():.2f} +- {se(m):.2f} | {m[:G].mean():.2f} +- {se(m[:G]):.2f} {m[G:].mean():.2f} +- {se(m[G:]):.2f} spread {q.std():.1f} range {q.min():.0f} {q.max():.0f} acc {a:.2f}',flush=True)
d=D(x,u,n,rs); print(f'D at the end {d[:G].mean():.1f} {d[G:].mean():.1f} +- {se(d[G:]):.1f}',flush=True)
