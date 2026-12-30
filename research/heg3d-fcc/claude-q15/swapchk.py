"""python swapchk.py CELL NU:ND RS SAMPLES [trace] : settled spins in a plain (capped three-body) state.
trace: D along the saved positions of the runs v_CELL_RS_s?.json.ck.npz. Else: 128 chains with one-electron moves and exact exchanges of a random up and a random down electron, 64 from the
last positions of run 1 and 64 uniform at random. D = opposite minus same spin pairs within 2 rs."""
import sys,glob,time,ctypes,numpy as np,export
from heg import lib,P,D as cd
c,u,rs,M=sys.argv[1],tuple(int(v) for v in sys.argv[2].split(':')),int(sys.argv[3]),int(sys.argv[4]); g,th,_=export.load(f'runs/h{c}_{rs}.npz',u,rs); export.params(g,th); g.set(th); n=g.n; S=np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1)])@g.A
iu=np.triu_indices(n,1); sp=np.arange(n)<u[0]; same=(sp[:,None]==sp[None])[iu]
def Dv(x):
    o=[]
    for r in x.reshape(-1,n,3):
        d=(r[:,None]-r[None])[iu]; d=d-np.round(d@g.Ai)@g.A; m=np.where(np.linalg.norm(d,axis=1)<4*rs)[0]; q=np.min([np.linalg.norm(d[m]+v,axis=1) for v in S],0)<2*rs; o.append(float((q&~same[m]).sum())-(q&same[m]).sum())
    return np.array(o)
se=lambda q:q.std(ddof=1)/len(q)**.5; f=lambda q:f'{q.mean():.1f}+-{se(q):.1f}'
if 'trace' in sys.argv:
    print(c,rs,'uniform',f(Dv(g.uniform(64,5))))
    for p in sorted(glob.glob(f'runs/v_{c}_{rs}_s?.json.ck.npz')):
        z=np.load(p); C=z['s_c']; e=z['s_e'].mean((1,2)); print(p[7:-13],'D by block',' '.join(f'{Dv(C[b,:,-1]).mean():.0f}' for b in range(len(C))),'| se',round(se(Dv(C[-1,:,-1])),1),'| E halves',np.round([e[:len(e)//2].mean(),e[len(e)//2:].mean()],2),flush=True)
    sys.exit()
W=128; r=np.random.default_rng(777+rs); x=np.concatenate([np.load(f'runs/v_{c}_{rs}_s1.json.ck.npz')['x'][:64],g.uniform(64,777+rs)]); step=.15*rs; t0=time.time(); d=[Dv(x)]; e=[]; la=np.zeros(W); a=np.zeros(W); k=0; w=np.arange(W); print('start D',f(d[0][:64]),f(d[0][64:]),flush=True)
def fresh(x): l=np.zeros(W); lib.logs(W,P(x),P(l)); return l
B=40
while len(e)*W<M:
    lib.metro(W,P(x),P(la),4*n,cd(step),1,ctypes.c_uint64(777000+k),P(a)); 
    if k<B: step*=float(np.exp(a.mean()-.5))
    la=fresh(x); s=0
    for t in range(40):
        i=r.integers(u[0],size=W); j=u[0]+r.integers(u[1],size=W); y=x.reshape(W,n,3).copy(); y[w,i],y[w,j]=y[w,j].copy(),y[w,i].copy(); y=np.ascontiguousarray(y.reshape(W,-1)); l=fresh(y); q=np.log(r.random(W))<2*(l-la); x[q]=y[q]; la[q]=l[q]; s+=q.mean()/40
    d.append(Dv(x))
    if k>=B: e.append(g.measure(x)['E'])
    if k<4 or k%8==7: h=np.array(d[-8:]).mean(0); m=np.array(e).mean(0) if e else np.zeros(W); print(f'{k+1} step {step:.1f} acc {a.mean():.2f} swap {s:.3f} log|psi| {np.median(la[:64]):.1f} {np.median(la[64:]):.1f} D {f(h[:64])} {f(h[64:])} | {len(e)*W} E {m.mean():.2f}+-{se(m):.2f} from run {m[:64].mean():.2f} random {m[64:].mean():.2f}+-{se(m[64:]):.2f} | {time.time()-t0:.0f}s',flush=True)
    k+=1
np.savez(f'runs/swapchk_{c}_{rs}.npz',d=np.array(d),e=np.array(e),x=x)
