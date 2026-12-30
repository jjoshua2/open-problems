"""swap.py RS SAMPLES : chains of a frozen 274-electron rounds state with spin swaps. A block is 10 drift moves, 10 plain moves and 20 tries to exchange a random up and a random down electron, accepted on |psi|^2.
128 walkers: 64 from the plain state, 64 from random starts, taken where fresh.py left them (rs 70: relaxed here as in fresh.py). 40 warm-up blocks, then one energy per block. Energies from before this script are not used. D = opposite minus same spin pairs within 2 rs. Saved after every block."""
import sys,os,json,time,numpy as np
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
rs,M=int(sys.argv[1]),int(sys.argv[2]); ck=f'runs/swap_{rs}.ck.npz'; seed=json.load(open('seeds.json'))[str(rs)]; n=274; G=64; W=128; B=40; NS=20
inst=dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')); p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz')); E=Engine(inst,p,'double'); T0=time.time()
s=lambda k,j:int(np.random.default_rng([seed,3,k,j]).integers(2**62)); A=np.array([[0,1,1],[1,0,1],[1,1,0]],float)*(4*np.pi/3*n*rs**3/2)**(1/3); Ai=np.linalg.inv(A); S=np.array([[i,j,k] for i in(-1,0,1) for j in(-1,0,1) for k in(-1,0,1)])@A
iu=np.triu_indices(n,1); sp=np.arange(n)<137; same=(sp[:,None]==sp[None])[iu]
def D(x):
    o=[]
    for r in x.reshape(-1,n,3):
        d=(r[:,None]-r[None])[iu]; d=d-np.round(d@Ai)@A; q=np.linalg.norm(d,axis=1); m=np.where(q<4*rs)[0]; qm=np.min([np.linalg.norm(d[m]+v,axis=1) for v in S],0)<2*rs; o.append(float((qm&~same[m]).sum())-(qm&same[m]).sum())
    return np.array(o)
def swaps(x,la,k):
    r=np.random.default_rng([seed,4,k]); c=0; w=np.arange(W)
    for t in range(NS):
        i=r.integers(137,size=W); j=137+r.integers(137,size=W); y=x.reshape(W,n,3).copy(); y[w,i],y[w,j]=y[w,j].copy(),y[w,i].copy(); y=y.reshape(W,-1); l=E.run(p,y)[0]; a=np.log(r.random(W))<2*(l-la); x[a]=y[a]; la[a]=l[a]; c+=a.mean()
    return x,la,c/NS
if os.path.exists(ck): z=dict(np.load(ck)); x,ta,k,e,d,bank=z['x'],float(z['ta']),int(z['k']),list(z['e']),list(z['d']),list(z['bank'])
else:
    f=f'runs/fresh_{rs}.ck.npz'; ta=.009*rs**2
    if os.path.exists(f): x=np.load(f)['x']
    else:
        r=np.random.default_rng([seed,3]); X=np.load(f'/home/claude/q15/runs/h{n}_{rs}.npz')['X']; x=np.concatenate([X[r.permutation(len(X))[:G]],(r.random((G,n,3))*E.cell.box*rs).reshape(G,-1)]); ref=np.median(E.run(p,x[:G])[0]); t=1e-4*rs**2; todo=np.arange(G,W); j=0
        while len(todo) and j<100:
            x[todo],la,a=E.sample(p,x[todo],t,40,s(j,9),drift=0); t=min(t*np.exp(a-.4),.0011*rs**2)
            if j>=2: x[todo],la,_=E.sample(p,x[todo],ta,20,s(j,8))
            todo=todo[la<ref-40]; j+=1
        assert not len(todo); print(f'rs {rs} random starts relaxed after {j} rounds',flush=True)
    k=0; e=[]; d=[D(x)]; bank=[]; print(f'rs {rs} start D stored {d[0][:G].mean():.1f} random {d[0][G:].mean():.1f}',flush=True)
se=lambda q:q.std(ddof=1)/len(q)**.5
while len(e)*W<M:
    x,_,a=E.sample(p,x,ta,10,s(k,0)); x,la,b=E.sample(p,x,ta/8,10,s(k,1),drift=0); x,la,c=swaps(x,la,k); d.append(D(x)); q=d[-1]
    if k<B: ta*=np.exp(a-.6)
    if k<B and k%5==4: print(f'rs {rs} warm-up {k+1}: D stored {q[:G].mean():.1f} random {q[G:].mean():.1f} +- {se(q[G:]):.1f} log|psi| {np.median(la[:G]):.1f} {np.median(la[G:]):.1f} acc {a:.2f} {b:.2f} swap {c:.3f} t {time.time()-T0:.0f}',flush=True)
    if k>=B:
        v=E.energy(p,x)[0]/n*1e6; e.append(v); m=np.array(e).mean(0); h=np.array(d[B+1:]).mean(0)
        if len(e)%8==1: bank.append(np.concatenate([x,v[:,None]],1))
        print(f'rs {rs} {len(e)*W} samples {m.mean():.2f} +- {se(m):.2f} | stored {m[:G].mean():.2f} random {m[G:].mean():.2f} +- {se(m[G:]):.2f} | D {h[:G].mean():.1f} {h[G:].mean():.1f} +- {se(h[G:]):.1f} | median {np.median(e):.1f} spread {np.std(e):.1f} range {np.min(e):.0f} {np.max(e):.0f} swap {c:.3f} t {time.time()-T0:.0f}',flush=True)
    k+=1; np.savez(ck+'.t.npz',x=x,ta=ta,k=k,e=np.array(e),d=np.array(d),bank=np.array(bank)); os.replace(ck+'.t.npz',ck)
