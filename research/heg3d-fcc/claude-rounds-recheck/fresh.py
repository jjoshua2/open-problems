"""fresh.py RS SAMPLES : fresh chains of a frozen 274-electron rounds state (second version). 128 walkers, 64 from stored plain-state positions, 64 uniform at random.
Random starts first relax with rounds of 40 plain and 20 drift moves until log|psi| is within 40 of the median of the stored starts (at most 100 rounds). Any that do not are left out of the averages and counted: the rule looks only at log|psi|, before any energy.
Then 40 warm-up blocks of 10 drift and 10 plain moves for all, then passes of the same block and one energy. Old double build, checked against JAX x64 on this machine. Saved after every block."""
import sys,os,json,time,numpy as np
root='/home/claude/rold/qmbl-gas-rounds-spin'; sys.path[:0]=[root+'/train',root]
from engine import Engine
rs,M=int(sys.argv[1]),int(sys.argv[2]); out=f'runs/fresh_{rs}'; ck=out+'.ck.npz'; seed=json.load(open('seeds.json'))[str(rs)]; n=274; G=64; B=40
inst=dict(model='HEG3D',lattice='fcc',n_sites=n,boundary='P',params=dict(N_up=137,N_dn=137,rs=rs,twist='Gamma')); p=dict(np.load(f'/home/claude/rq/research/heg3d-fcc/claude-q15-rounds/states/fcc_274_P_137_137_{rs}/params.npz')); E=Engine(inst,p,'double'); T0=time.time()
s=lambda k,j:int(np.random.default_rng([seed,2,k,j]).integers(2**62))
def save(**z): np.savez(ck+'.t.npz',**z); os.replace(ck+'.t.npz',ck)
if os.path.exists(ck): z=dict(np.load(ck)); x,ta,k,e,bank,ok=z['x'],float(z['ta']),int(z['k']),list(z['e']),list(z['bank']),z['ok']
else:
    r=np.random.default_rng([seed,2]); X=np.load(f'/home/claude/q15/runs/h{n}_{rs}.npz')['X']; x=np.concatenate([X[r.permutation(len(X))[:G]],(r.random((G,n,3))*E.cell.box*rs).reshape(G,-1)]); ref=np.median(E.run(p,x[:G])[0]); t=np.full(3,1e-4*rs**2)
    todo=np.arange(G,2*G); j=0
    while len(todo) and j<100:
        x[todo],la,a=E.sample(p,x[todo],t[0],40,s(j,9),drift=0); t[0]=min(t[0]*np.exp(a-.4),.0011*rs**2); 
        if j>=2: x[todo],la,_=E.sample(p,x[todo],.009*rs**2,20,s(j,8))
        todo=todo[la<ref-40]; j+=1
        if j%5==0 or not len(todo): print(f'rs {rs} relax {j} rounds: {len(todo)} random starts left, lowest log|psi| {la.min()-ref:.0f} acc {a:.2f} t {time.time()-T0:.0f}',flush=True)
    ok=np.ones(2*G,bool); ok[todo]=False; ta=.009*rs**2; k=0; e=[]; bank=[]; print(f'rs {rs} not relaxed, left out: {todo}',flush=True); save(x=x,ta=ta,k=k,e=e,bank=bank,ok=ok)
w=np.where(ok)[0]; g0,g1=w[w<G],w[w>=G]
while len(e)*len(w)<M:
    x[w],_,a=E.sample(p,x[w],ta,10,s(k,0)); x[w],l,b=E.sample(p,x[w],ta/8,10,s(k,1),drift=0)
    if k<B: ta*=np.exp(a-.6)
    if k>=B or k%10==9:
        v=np.full(2*G,np.nan); v[w]=E.energy(p,x[w])[0]/n*1e6
        if k<B: print(f'rs {rs} warm-up {20*(k+1)}: stored {v[g0].mean():.1f} random {v[g1].mean():.1f} median {np.median(v[w]):.1f} log|psi| {np.median(l[:len(g0)]):.1f} {np.median(l[len(g0):]):.1f} acc {a:.2f} {b:.2f} t {time.time()-T0:.0f}',flush=True)
        else:
            e.append(v); m=np.array(e)[:,w].mean(0); A=len(g0)
            if len(e)%8==1: bank.append(np.concatenate([x[w][:],v[w][:,None]],1))
            se=lambda q:q.std(ddof=1)/len(q)**.5
            print(f'rs {rs} {len(e)*len(w)} samples {m.mean():.2f} +- {se(m):.2f} | stored {m[:A].mean():.2f} +- {se(m[:A]):.2f} random {m[A:].mean():.2f} +- {se(m[A:]):.2f} | median {np.median(np.array(e)[:,w]):.1f} spread {np.nanstd(e):.1f} range {np.nanmin(e):.0f} {np.nanmax(e):.0f} acc {a:.2f} {b:.2f} t {time.time()-T0:.0f}',flush=True)
    k+=1; save(x=x,ta=ta,k=k,e=np.array(e),bank=np.array(bank),ok=ok)
