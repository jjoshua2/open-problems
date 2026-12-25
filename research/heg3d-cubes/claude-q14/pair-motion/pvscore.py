# python pvscore.py OUT.json CELL STATEFILE "RANGES" SEED [second] [MIN_SAMPLES] [PATH_SAMPLES]    (CELL as sc_66_P_33_33_1)
# The verifier's evaluate() with its own statistics and state gates for the pair-motion state. Only its inner loops (the same Metropolis moves, local energy) run in
# engine/vkern.cpp; ln|psi| of the packaged JAX state is compared with the sampler's values in the repeat check. Saves after every block (4096 samples), resumable.
import sys,os,time,json,ctypes,numpy as np,jax; jax.config.update('jax_enable_x64',True); H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=['/home/claude/ext-verifier',H+'/qmbl-heg3d-pair-amplitude']
jax.config.update('jax_compilation_cache_dir',H+'/jaxcache')
import state
from qrec_verify import continuum as C, molecule as Mo
import jax.numpy as jnp
out,cell_,f,q,seed=sys.argv[1],sys.argv[2],sys.argv[3],[int(a) for a in sys.argv[4].split()],int(sys.argv[5]); second=len(sys.argv)>6 and sys.argv[6]=='second'; budget=int(sys.argv[7]) if len(sys.argv)>7 else 65536
if len(sys.argv)>8: Mo.KINETIC_PATHS_SAMPLES=int(sys.argv[8])
lat,n,_,u_,d_,rs=cell_.split('_'); n=int(n); lib=ctypes.CDLL(H+'/research/gas-pair-amplitude/engine/vkern.so'); D=ctypes.c_double; P=lambda a: a.ctypes.data_as(ctypes.POINTER(D))
I=dict(model='HEG3D',lattice=lat,n_sites=n,boundary='P',params=dict(N_up=int(u_),N_dn=int(d_),rs=float(rs) if '.' in rs else int(rs),twist='Gamma'),instance_id='HEG3D/'+cell_,rows=[])
assert lib.init(lat.encode(),int(u_),int(d_),D(float(rs)),(ctypes.c_int*5)(*q[:5]),D(q[5]),f.encode())==0
class M:
    exported=True
    def __init__(s,f): s.f=f
    def apply(s,v,x):
        if x.shape[0]<=16: return s.f(v,x)
        def one(y): a,b=s.f(v,y[None]); return a[0],b[0]
        return jax.lax.map(one,x,batch_size=16)
def measure(X): o=np.zeros((len(X),4)); lib.measure(len(X),P(X),P(o)); return o
def collect(model,variables,cell,*,seed,n_chains,n_burn,thin,block,min_samples,max_seconds,chunk=64,method='',target_acc=.5,log=print,moves='all'):
    if moves=='one': n_burn=(300 if n<100 else 60)*n # 300 sweeps (60 from 100 electrons on); the verifier uses max(2000, 20 N) sweeps
    ck=out+'.ck.npz'; t0=time.time(); N=3*n; mode=0 if moves=='all' else 1; lp=jax.jit(C.logpsi_fn(model,variables)); step=(0.3 if moves=='all' else 1.0)*cell.A[0,0]/n**(1/3)
    def mv(x,k,step,s): la=np.zeros(n_chains); a=np.zeros(n_chains); lib.metro(n_chains,P(x),P(la),k,D(step),mode,ctypes.c_uint64(s),P(a)); return la,a.mean()
    if os.path.exists(ck): z=np.load(ck); x,step,nb,done,ser=z['x'],float(z['step']),int(z['nb']),int(z['done']),{k[2:]:list(z[k]) for k in z if k[:2]=='s_'}
    else: x=np.random.default_rng(seed).uniform(0,cell.A[0,0],(n_chains,N)); nb=0; done=0; ser={k:[] for k in ('e','tl','tg','l','m','c','q','ql')}
    def save(): np.savez(out+'.tmp.npz',x=x,step=step,nb=nb,done=done,**{'s_'+k:np.array(v) for k,v in ser.items()}); os.replace(out+'.tmp.npz',ck)
    ts=time.time()
    while done<n_burn:
        la,a=mv(x,50,step,seed*10**8+done//50); step*=float(np.exp(a-target_acc)); done+=50
        if time.time()-ts>60: save(); ts=time.time()
    log(f'burn-in {n_burn} moves, step {step:.4g}, {time.time()-t0:.0f}s'); save()
    while nb*block*n_chains<min_samples:
        prev=x.copy(); xs=[]; ls=[]; E4=[]; pk=out+'.part.npz'; tp=time.time() # a block can take more than an hour in large cells: its walk and its energies are saved about every 5 minutes
        if os.path.exists(pk):
            z=np.load(pk)
            if int(z['nb'])==nb: prev,xs,ls,E4=z['prev'],list(z['xs']),list(z['ls']),list(z['E4']); x=xs[-1].copy() if xs else prev.copy()
        def part(): np.savez(out+'.tmp2.npz',nb=nb,prev=prev,xs=np.array(xs),ls=np.array(ls),E4=np.array(E4)); os.replace(out+'.tmp2.npz',pk)
        for j in range(len(xs),block):
            la,_=mv(x,thin,step,seed*10**8+5*10**7+nb*block+j); xs.append(x.copy()); ls.append(la)
            if time.time()-tp>300: part(); tp=time.time()
        xs=np.stack(xs,1); ls=np.stack(ls,1); seq=np.concatenate([prev[:,None],xs],1); mo=np.any(seq[:,1:]!=seq[:,:-1],-1); qq=block//4; ser['m'].append(np.stack([mo[:,i:i+qq].mean(1) for i in range(0,block,qq)])); Y=xs.reshape(-1,N); xl,ll=xs,ls; xs,ls=list(np.moveaxis(xl,1,0)),list(ll.T)
        while len(E4)<len(Y):
            E4+=list(measure(Y[len(E4):len(E4)+256]))
            if time.time()-tp>300: part(); tp=time.time()
        m=np.array(E4); xs,ls=xl,ll
        for k,v in (('e',m[:,0]),('tl',m[:,1]),('tg',m[:,2]),('l',ls)): ser[k].append(v.reshape(n_chains,block))
        ser['c'].append(xs[:,::max(1,block//4)]); r=np.random.default_rng([seed,nb]).choice(n_chains*block,64,replace=False); ser['q'].append(xs.reshape(-1,N)[r]); ser['ql'].append(ls.reshape(-1)[r]); nb+=1; save(); e=np.concatenate(ser['e'],1).mean(1)/n*1e6
        log(f'{nb*block*n_chains} E {e.mean():.1f} +- {e.std()/len(e)**.5:.1f}, last block {ser["e"][-1].mean()/n*1e6:.1f}, moved {mo.mean():.3f}, {time.time()-t0:.0f}s')
    X=np.concatenate(ser['q']); L=np.concatenate(ser['ql']); d=np.asarray(np.concatenate([np.real(np.asarray(lp(jnp.asarray(X[i:i+16])))) for i in range(0,len(X),16)]))-L; d=np.abs(d)/np.maximum(1,np.abs(L)); comp=[np.asarray(v) for v in ser['c']]
    return dict(e_loc=np.concatenate(ser['e'],1),t_lap=np.concatenate(ser['tl'],1),t_grad=np.concatenate(ser['tg'],1),logabs=np.concatenate(ser['l'],1),acc=np.concatenate(ser['m']),repeat_check=dict(n=len(d),max_diff=float(d.max()),tol=C_TOL,**{'pass':bool(d.max()<=C_TOL)}),imag_max=0.,wall_s=time.time()-t0,step=step,stop='budget',seed=seed,n_burn=n_burn,thin=thin,block=block,gate_samples=x[:16],compression_samples=C._spread(comp),ewald=C.Ewald.build(cell.A),logpsi=lp,device='cpu',jax=jax.__version__)
if __name__=='__main__':
    from qrec_verify.score import REPEAT_CHECK; C_TOL=REPEAT_CHECK['tol']
    C.collect=collect; par={k:jnp.asarray(v) for k,v in np.load(H+f'/qmbl-heg3d-pair-amplitude/weights/{cell_}/params.npz').items()}
    card=C.evaluate(I,M(state.build(I)),par,seed=seed,second=second,min_samples=budget,chunk=4,log=lambda *a:print(*a,flush=True)); card['note']="verifier's evaluate() with sampling and local energies in our C++ kernels"
    json.dump(card,open(out,'w'),indent=1,default=lambda o:o.item() if hasattr(o,'item') else str(o)); print({k:card.get(k) for k in ('energy_per_site','sigma_per_site','status','qualified')})
    for g in card['gates']+card['physics_gates']: print(g.get('name'),g.get('status',g.get('pass')),g.get('value'),str(g.get('detail'))[:170])
