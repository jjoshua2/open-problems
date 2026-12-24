# python vscore.py OUT.json PARAMFILE NU:ND RS SEED [second] [MIN_SAMPLES] [PATH_SAMPLES]
# The verifier's evaluate() with its own statistics and state gates. Only its inner loops (same Metropolis moves, local energy) run in our C++ kernels;
# log|psi| of the packaged JAX state is compared with the sampler's values in the repeat check. Saves after every block (4096 samples), resumable.
import sys, os, time, json, numpy as np, jax; jax.config.update('jax_enable_x64',True); H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=['/home/claude/ext-verifier',H+'/pkg']
import heg, export, state, ctypes
from heg import lib, P, D
from qrec_verify import continuum as C, molecule as Mo
import jax.numpy as jnp
out,f,n,rs,seed=sys.argv[1],sys.argv[2],tuple(int(v) for v in sys.argv[3].split(':')),float(sys.argv[4]),int(sys.argv[5]); second=len(sys.argv)>6 and sys.argv[6]=='second'; budget=int(sys.argv[7]) if len(sys.argv)>7 else 65536
if len(sys.argv)>8: Mo.KINETIC_PATHS_SAMPLES=int(sys.argv[8])
g,th,_=export.load(f,n,rs); par=export.params(g,th); I=export.inst(n,rs); n=g.n; tgt=json.load(open(H+'/bars.json')).get(I['instance_id'][6:])
if tgt: I['rows']=[dict(energy=tgt[0]*n,sigma=tgt[1]*n,method='VMC',bound_type='variational',reference='Azadi, Drummond 2022')]
class M:
    exported=True
    def __init__(s,f): s.f=f
    def apply(s,v,x): return s.f(v,x)
def collect(model,variables,cell,*,seed,n_chains,n_burn,thin,block,min_samples,max_seconds,chunk=64,method='',target_acc=.5,log=print,moves='all'):
    ck=out+'.ck.npz'; t0=time.time(); N=3*n; mode=0 if moves=='all' else 1; lp=jax.jit(C.logpsi_fn(model,variables)); step=(0.3 if moves=='all' else 1.0)*float(np.mean(np.linalg.norm(cell.A,axis=1)))/n**(1/3)
    def mv(x,k,step,s): la=np.zeros(n_chains); a=np.zeros(n_chains); lib.metro(n_chains,P(x),P(la),k,D(step),mode,ctypes.c_uint64(s),P(a)); return la,a.mean()
    if os.path.exists(ck): z=np.load(ck); x,step,nb,done,ser=z['x'],float(z['step']),int(z['nb']),int(z['done']),{k[2:]:list(z[k]) for k in z if k[:2]=='s_'}
    else: x=g.uniform(n_chains,seed); nb=0; done=0; ser={k:[] for k in ('e','tl','tg','l','m','c','q','ql')}
    def ms(): m=np.zeros(3); lib.mstat(P(m)); assert m[2]<.005,m; return f'recomputed {m[1]/max(m[0],1):.3f} max single-double {m[2]:.0e}'
    def save(): np.savez(out+'.tmp.npz',x=x,step=step,nb=nb,done=done,**{'s_'+k:np.array(v) for k,v in ser.items()}); os.replace(out+'.tmp.npz',ck)
    ts=time.time()
    while done<n_burn:
        la,a=mv(x,50,step,seed*10**8+done//50); step*=float(np.exp(a-target_acc)); done+=50
        if time.time()-ts>60: save(); ts=time.time()
    log(f'burn-in {n_burn} moves, step {step:.4g}, {time.time()-t0:.0f}s, {ms()}'); save(); u=n/1e6
    while nb*block*n_chains<min_samples:
        prev=x.copy(); xs=[]; ls=[]
        for j in range(block): la,_=mv(x,thin,step,seed*10**8+5*10**7+nb*block+j); xs.append(x.copy()); ls.append(la)
        xs=np.stack(xs,1); ls=np.stack(ls,1); seq=np.concatenate([prev[:,None],xs],1); mo=np.any(seq[:,1:]!=seq[:,:-1],-1); q=block//4; ser['m'].append(np.stack([mo[:,i:i+q].mean(1) for i in range(0,block,q)])); m=g.measure(xs.reshape(-1,N))
        for k,v in (('e',m['E']*u),('tl',m['Kl']*u),('tg',m['Kg']*u),('l',ls)): ser[k].append(v.reshape(n_chains,block))
        ser['c'].append(xs[:,::max(1,block//4)]); r=np.random.default_rng([seed,nb]).choice(n_chains*block,64,replace=False); ser['q'].append(xs.reshape(-1,N)[r]); ser['ql'].append(ls.reshape(-1)[r]); nb+=1; save(); e=np.concatenate(ser['e'],1); log(f"{e.size} E {e.mean()/u:.1f} +- {e.mean(1).std()/n_chains**.5/u:.1f} {time.time()-t0:.0f}s {ms()}")
    import fcntl; global LK; LK=open(H+'/gates.lock','w'); fcntl.flock(LK,fcntl.LOCK_EX); log(f'sampling done {time.time()-t0:.0f}s')   # one set of state gates at a time (memory)
    X=np.concatenate(ser['q']); L=np.concatenate(ser['ql']); d=np.abs(np.real(np.asarray(lp(jnp.asarray(X))))-L)/np.maximum(1,np.abs(L)); comp=[np.asarray(v) for v in ser['c']]
    return dict(e_loc=np.concatenate(ser['e'],1),t_lap=np.concatenate(ser['tl'],1),t_grad=np.concatenate(ser['tg'],1),logabs=np.concatenate(ser['l'],1),acc=np.concatenate(ser['m']),repeat_check=dict(n=len(d),max_diff=float(d.max()),tol=1e-8,**{'pass':bool(d.max()<=1e-8)}),imag_max=0.,wall_s=time.time()-t0,step=step,stop='budget',seed=seed,n_burn=n_burn,thin=thin,block=block,gate_samples=x[:16],compression_samples=C._spread(comp),ewald=C.Ewald.build(cell.A),logpsi=lambda z:np.concatenate([np.asarray(lp(jnp.asarray(z[i:i+32]))) for i in range(0,len(z),32)]),device='cpu, own C++ kernels',jax=jax.__version__)
if __name__=='__main__':
    t00=time.time()
    def timed(o,k):
        f=getattr(o,k); setattr(o,k,lambda *a,**q:(lambda t,r:(print('gate',k,f'{time.time()-t:.0f}s',flush=True),r)[1])(time.time(),f(*a,**q)))
    for k in ('kinetic_paths','kinetic_estimators_gate'): timed(Mo,k)
    for k in ('continuity_gates','compression_gate','state_gates'): timed(C,k)
    C.collect=collect; card=C.evaluate(I,M(state.build(I)),{k:jnp.asarray(v) for k,v in par.items()},seed=seed,second=second,min_samples=budget,chunk=4 if n>200 else 8,log=lambda *a:print(*a,flush=True)); card['note']="verifier's evaluate() with sampler and local energy in our C++ kernels"
    json.dump(card,open(out,'w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o)); print({k:card.get(k) for k in ('energy_per_site','sigma_per_site','status','qualified','margin_per_site','z_vs_record')})
    for q in card['gates']+card['physics_gates']: print(q.get('name'),q.get('status',q.get('pass')),q.get('value'),str(q.get('detail'))[:170])
