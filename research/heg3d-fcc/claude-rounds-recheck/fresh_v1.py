"""fresh.py RS SAMPLES : fresh chains of a frozen 274-electron rounds state. 128 walkers, 64 from stored plain-state positions and 64 uniform at random, 600 warm-up moves each (the published runs used 100), then passes of 10 drift and 10 plain moves. Old double build, compared with JAX x64 on this machine first. Saved after every pass."""
import sys,os,json,time,numpy as np
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
rs,M=int(sys.argv[1]),int(sys.argv[2]); out=f'runs/fresh_{rs}'; ck=out+'.ck.npz'; seed=json.load(open('seeds.json'))[str(rs)]; n=274; G=64
inst=dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')); p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz')); E=Engine(inst,p,'double'); T0=time.time()
s=lambda k,j:int(np.random.default_rng([seed,k,j]).integers(2**62))
if os.path.exists(ck): z=np.load(ck); x,tau,sm,k,e,b,bank=z['x'],z['tau'],z['sm'],int(z['k']),list(z['e']),list(z['b']),list(z['bank'])
else:
    r=np.random.default_rng([seed,999]); X=np.load(f'/home/claude/q15/runs/h{n}_{rs}.npz')['X']; x=np.concatenate([X[r.permutation(len(X))[:G]],(r.random((G,n,3))*E.cell.box*rs).reshape(G,-1)]); tau=np.full(2,.009*rs**2); sm=np.full(2,.0006*rs**2); k=0; e=[]; b=[]; bank=[]
B=60
while len(e)*2*G<M:
    a=[0,0]
    for g in (0,1):
        q=slice(g*G,(g+1)*G)
        if k<B:
            pl=g==1 and k<10; t=sm if pl else tau; x[q],_,a[g]=E.sample(p,x[q],t[g],10,s(k,g),drift=0 if pl else 1); t[g]*=np.exp((a[g]-(.4 if pl else .6)))
        else: x[q],_,a[g]=E.sample(p,x[q],tau[g],10,s(k,g)); x[q],_,_=E.sample(p,x[q],tau[g]/8,10,s(k,g+2),drift=0)
    if k<B and k%10==9: v=E.energy(p,x)[0]/n*1e6; b.append(v); print(f'rs {rs} warm-up {10*(k+1)}: stored starts {v[:G].mean():.1f} random starts {v[G:].mean():.1f} acc {a[0]:.2f} {a[1]:.2f} t {time.time()-T0:.0f}',flush=True)
    if k>=B:
        v=E.energy(p,x)[0]/n*1e6; e.append(v); m=np.array(e).mean(0)
        if len(e)%8==1: bank.append(np.concatenate([x,v[:,None]],1))
        print(f'rs {rs} {len(e)*2*G} samples {m.mean():.2f} +- {m.std(ddof=1)/len(m)**.5:.2f} stored {m[:G].mean():.2f} random {m[G:].mean():.2f} +- {m[G:].std(ddof=1)/8:.2f} spread {np.std(e):.1f} range {np.min(e):.0f} {np.max(e):.0f} acc {a[0]:.2f} {a[1]:.2f} t {time.time()-T0:.0f}',flush=True)
    k+=1; np.savez(ck+'.t.npz',x=x,tau=tau,sm=sm,k=k,e=np.array(e),b=np.array(b),bank=np.array(bank)); os.replace(ck+'.t.npz',ck)
