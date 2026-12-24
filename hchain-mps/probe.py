"""What the untouched NetKet 3.22.4 sampler (no warm-up) hands the energy routine in the first block. probe.py INSTANCE PARAMS SEED..."""
import sys, json, os; sys.path[:0] = [os.environ['QMBL_VERIFIER'], '.']
import jax,numpy as np; jax.config.update('jax_enable_x64',True); import jax.numpy as jnp, netket as nk
from qrec_verify import score as SC, hamiltonians as Hm
import hchain_mps as M
inst=json.load(open(sys.argv[1])); v=jax.tree_util.tree_map(jnp.asarray,SC.load_variables(sys.argv[2])); n=inst['n_sites']
sysm=Hm.build(inst); m=M.build_model(); k=jax.jit(M.make_kernel(m,inst))
for seed in map(int,sys.argv[3:]):
    sa=SC.default_sampler(sysm,inst); vs=nk.vqs.MCState(sa,model=m,variables=v,sampler_seed=seed,n_samples=64*32,n_discard_per_chain=0)
    vs.sample(chain_length=1,n_discard_per_chain=255)
    x=np.asarray(vs.sample(chain_length=32,n_discard_per_chain=0)).reshape(64,32,-1); lp=np.asarray(vs.log_value(x.reshape(-1,2*n))).real.reshape(64,32)
    e=np.asarray(k(v,x.reshape(2048,-1))).reshape(64,32)
    print(sys.argv[2],'seed',seed,'finite',np.isfinite(e).mean(),'zero amplitude',(lp<-600).sum(0)[[0,1,2,4,8,16,31]],'mean by sweep',np.round(np.nanmean(e,0)[[0,1,2,4,8,16,31]]/n,5),'block mean',np.nanmean(e)/n,flush=True)
