import sys,time,json,os,numpy as np   # VERIFIER=<checkout> python repeats.py <folder with host_state.py, state.npz, instance.json>
sys.path.insert(0,os.environ['VERIFIER']); os.environ['JAX_PLATFORMS']='cpu'
import jax; jax.config.update('jax_enable_x64',True); import netket as nk
from qrec_verify import external as EX, score as SC, hamiltonians as Hm
P=sys.argv[1]
if __name__=='__main__':
    inst=json.load(open(P+'/instance.json')); sy=Hm.build(inst); st=EX.load_state(f'python:{P}/host_state.py:build',P+'/state.npz',inst); fn=st.model.host.fn; n=sy.hilbert.size
    sa=SC.default_sampler(sy,inst); vs=nk.vqs.MCState(sa,model=st.model,variables=st.variables,sampler_seed=1,n_samples=64,n_discard_per_chain=0)
    x=np.asarray(vs.sample(chain_length=2,n_discard_per_chain=0)).reshape(-1,n)[:104]
    xp=np.asarray(sy.hamiltonian.get_conn_padded(x)[0]).reshape(-1,n).astype(np.int8)
    first=np.r_[True,np.any(xp[1:]!=xp[:-1],axis=1)]; d=xp[first]; print('rows',len(xp),'distinct',len(d),flush=True)
    for name,a in (('full',xp),('distinct',d),('full',xp),('distinct',d)):
        t=time.perf_counter(); v=fn(a); print(name,round((time.perf_counter()-t)/104*1e3,1),'ms/energy',flush=True)
        if name=='full': F=v
    print('largest difference',np.abs(F-v[np.cumsum(first)-1]).max())
    st.close()
