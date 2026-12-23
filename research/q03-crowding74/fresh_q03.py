"""Fresh direct MCMC from crowd state + fdpsi eloc subset + paired IBP vs ext/lowq.
Init from alt configs (equilibrated parent), burn, save rounds; eloc on first
EL rounds (all chains). Paired gain: E_s via reverse IBP on crowd configs:
E_s=<exp(2u_s)(E_L^crowd+K|grad u_s|^2)>/<exp(2u_s)>, u_s=l_s-l_crowd,
K=5e5/n uHa/e (bohr grads). Chain jackknife for gains/absolutes."""
import os,sys,json,time
os.environ.setdefault("JAX_PLATFORMS","cpu"); os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE","false")
os.environ.setdefault("JAX_COMPILATION_CACHE_DIR",os.path.expanduser("~/workspace/qmbl-crowd-verify-e32721b/jaxcache"))
sys.path.insert(0,os.path.expanduser("~/workspace/qmbl-crowd-verify-e32721b"))
sys.path.insert(0,os.path.expanduser("~/workspace/qmbl-2140/verifier"))
import numpy as np, jax
jax.config.update("jax_enable_x64",True)
import jax.numpy as jnp
from crowd import make_variant
from qrec_verify.continuum import make_cell,Ewald,fd_step
from qrec_verify.molecule import kinetic_parts_batched
OUT=os.path.expanduser("~/workspace/qmbl-q03-crowding74")
QUEUED={74:-31904.19,114:-31891.73}; CLAIMABS={74:(-31906.55,2.01),114:(-31896.70,1.47)}
CLAIMGAIN={74:(0.643,0.086),114:(0.580,0.068)}
def run(n,seed=20261224,nchains=32,burn=400,rounds=16,stride=48,subset=16,el_rounds=16):
    fs={v:make_variant(n,v,xp=jnp) for v in ('ext','lowq','crowd')}
    def la_one(x): return fs['crowd'](x)[1]
    logabs=jax.jit(jax.vmap(la_one))
    cell=make_cell(2,"square",n//2,n//2,30.0); ew=Ewald.build(cell.A); pe=jax.jit(jax.vmap(ew.energy_fn(n)))
    L=float(cell.A[0,0]); rng=np.random.default_rng(seed+n)
    alt=np.load(os.path.expanduser(f"~/workspace/qmbl-alt-verify-jax/alt{n}_30_sample.npz"))["cfgs"]
    x=alt[-nchains:].copy(); la=np.array(logabs(jnp.asarray(x.reshape(nchains,-1))))
    print(n,"init la",float(la.mean()),flush=True)
    sigma=3.2; acc=att=0; la_hist=[]
    def step(x,la,sigma):
        nonlocal acc,att
        idx=rng.choice(n,size=subset,replace=False); prop=x.copy()
        prop[:,idx,:]=(prop[:,idx,:]+rng.normal(0,sigma,size=(nchains,subset,2)))%L
        lap=np.array(logabs(jnp.asarray(prop.reshape(nchains,-1))))
        ok=np.log(rng.uniform(size=nchains))<2*(lap-la)
        x[ok]=prop[ok]; la[ok]=lap[ok]; acc+=int(ok.sum()); att+=nchains
        return x,la
    t0=time.time()
    for s in range(burn):
        x,la=step(x,la,sigma)
        if (s+1)%50==0:
            a=acc/max(att,1); la_hist.append([s+1,float(la.mean()),a,sigma])
            sigma*=float(np.exp(np.clip(a-0.42,-0.4,0.4))); acc=att=0
            print(n,"burn",s+1,"la",round(float(la.mean()),2),"acc",round(a,3),"sig",round(sigma,2),"t",round(time.time()-t0),flush=True)
    acc=att=0; cfgs=[]; la_rounds=[]
    for r in range(rounds):
        for _ in range(stride): x,la=step(x,la,sigma)
        cfgs.append(x.copy()); la_rounds.append(float(la.mean()))
        print(n,"round",r+1,"la",round(float(la.mean()),2),"acc",round(acc/max(att,1),3),"t",round(time.time()-t0),flush=True)
    acceptance=float(acc/max(att,1))
    cfgs_arr=np.concatenate(cfgs,0)
    np.savez(f"{OUT}/crowd{n}_fresh.npz",cfgs=cfgs_arr,la_rounds=la_rounds,la_hist=la_hist)
    # compression sampled
    cs=cfgs_arr[:256]; base=np.concatenate([np.array(logabs(jnp.asarray(cs[i:i+32].reshape(32,-1)))) for i in range(0,len(cs),32)])
    comp={}
    for c in (0.7,0.85,0.95):
        xc=(L/2+c*(cs-L/2))%L
        lc=np.concatenate([np.array(logabs(jnp.asarray(xc[i:i+32].reshape(32,-1)))) for i in range(0,len(cs),32)])
        Bc=2*(lc-base)+2*n*np.log(c)
        comp[str(c)]=dict(max=float(Bc.max()),mean=float(Bc.mean()),frac_pos=float((Bc>0).mean()))
    print(n,"compression",comp,flush=True)
    # fdpsi eloc on el_rounds x chains (chunked, checkpoint)
    def lp(xb):
        def one(x):
            s,l=fs['crowd'](x); return l.astype(jnp.complex128)+jnp.log(s.astype(jnp.complex128))
        return jax.vmap(one)(xb)
    kin_fd=kinetic_parts_batched(lp,n*2,"fdpsi",fd_step(cell))
    @jax.jit
    def eloc_fd(xb):
        tl,tg=kin_fd(xb); return tl+pe(xb),tg+pe(xb)
    sub=np.concatenate(cfgs[:el_rounds],0); fd_e=[]; jf_e=[]
    for i in range(0,len(sub),16):
        a,b=eloc_fd(jnp.asarray(sub[i:i+16].reshape(16,-1)))
        fd_e.append(np.array(a)); jf_e.append(np.array(b))
        print(n,"fd",i+16,"/",len(sub),"t",round(time.time()-t0),flush=True)
        np.savez(f"{OUT}/crowd{n}_eloc_partial.npz",fd=np.concatenate(fd_e),jf=np.concatenate(jf_e))
    E=np.concatenate(fd_e).real.reshape(el_rounds,nchains)/n*1e6
    EJ=np.concatenate(jf_e).reshape(el_rounds,nchains)/n*1e6
    # paired: l_s, grad u_s on eloc configs
    grads={v:jax.jit(jax.vmap(jax.grad(lambda x,v=v: fs[v](x)[1]))) for v in fs}
    vals=jax.jit(jax.vmap(lambda x: jnp.stack([fs[v](x)[1] for v in ('ext','lowq','crowd')]+[fs[v](x)[0] for v in ('ext','lowq','crowd')])))
    Lv=[]; G={v:[] for v in fs}
    for i in range(0,len(sub),32):
        xb=jnp.asarray(sub[i:i+32].reshape(32,-1)); Lv.append(np.array(vals(xb)))
        for v in fs: G[v].append(np.array(grads[v](xb)))
        print(n,"paired batch",i+32,"t",round(time.time()-t0),flush=True)
    Lv=np.concatenate(Lv,0); Lv=Lv.reshape(el_rounds,nchains,6)
    for v in fs: G[v]=np.concatenate(G[v],0).reshape(el_rounds,nchains,-1)
    np.savez(f"{OUT}/crowd{n}_paired.npz",E=E,EJ=EJ,L=Lv,**{f"G_{v}":G[v] for v in fs})
    K=5e5/n; res=dict(n=n,seed=seed+n,nchains=nchains,burn=burn,rounds=rounds,stride=stride,el_rounds=el_rounds,
        acceptance=acceptance,sigma_bohr=float(sigma),la_hist=la_hist,la_rounds=la_rounds,
        compression_sampled=comp,E_crowd_fd=float(E.mean()),E_JF=float(EJ.mean()),eloc_std=float(E.std()))
    def jack(fn):
        full=fn(np.arange(nchains)); jk=np.array([fn(np.array([c for c in range(nchains) if c!=j])) for j in range(nchains)])
        se=float(np.sqrt((nchains-1)/nchains*np.sum((jk-jk.mean())**2))); return float(full),se
    res['E_crowd_jack']=jack(lambda ch: E[:,ch].mean())
    res['E_first_half']=float(E[:el_rounds//2].mean()); res['E_second_half']=float(E[el_rounds//2:].mean())
    # chain split equilibration: even/odd chains, first/second half la
    res['la_first_half_rounds']=float(np.mean(la_rounds[:rounds//2])); res['la_second_half_rounds']=float(np.mean(la_rounds[rounds//2:]))
    for j,v in enumerate(('ext','lowq')):
        u=(Lv[:,:,j]-Lv[:,:,2]); kin=K*((G[v]-G['crowd'])**2).sum(-1); y=E+kin
        def est(ch,u=u,y=y):
            uu=u[:,ch]; w=np.exp(2*(uu-uu.mean())); return float((w*y[:,ch]).sum()/w.sum())
        e_s,se_s=jack(est)
        gain,se_g=jack(lambda ch: est(ch)-E[:,ch].mean())
        w=np.exp(2*(u-u.mean())); ess=float(w.sum()**2/(w*w).sum()/w.size)
        res[v]=dict(E_bridge=e_s,E_bridge_se=se_s,gain_crowd_vs=gain,gain_se=se_g,ess_frac=ess,
            u_mean=float(u.mean()),u_std=float(u.std()),kin_mean=float(kin.mean()),
            sign_agree=float((Lv[:,:,3+j]*Lv[:,:,5]>0).mean()))
    res['queued']=QUEUED[n]; res['gain_vs_queued_claim_abs']=float(QUEUED[n]-res['E_crowd_jack'][0])
    res['claim_abs']=CLAIMABS[n]; res['claim_gain_vs_lowq']=CLAIMGAIN[n]
    res['entrant_anchored_queued_minus_paired_gain']=float(QUEUED[n]-res['ext']['gain_crowd_vs'])
    res['wall_s']=time.time()-t0
    print(json.dumps(res,indent=1),flush=True)
    return res
if __name__=="__main__":
    out={}
    if os.path.exists(f"{OUT}/fresh_q03.json"): out=json.load(open(f"{OUT}/fresh_q03.json"))
    for n in [int(a) for a in sys.argv[1:]]:
        out[str(n)]=run(n); json.dump(out,open(f"{OUT}/fresh_q03.json","w"),indent=1)
