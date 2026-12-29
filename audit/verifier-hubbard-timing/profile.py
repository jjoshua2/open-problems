# where does the time go: verifier or state, per sweep and per local energy (118+118 on 16x16)
import sys,time,json,os,numpy as np
V=sys.argv[1]; sys.path.insert(0,V); os.environ['JAX_PLATFORMS']='cpu'
import jax; jax.config.update('jax_enable_x64',True); import netket as nk
from qrec_verify import external as EX, score as SC, hamiltonians as Hm
P=sys.argv[2]; which=sys.argv[3:]
if __name__=='__main__':
    inst=json.load(open(P+'/instance.json')); sy=Hm.build(inst); st=EX.load_state(f'python:{P}/host_state.py:build',P+'/state.npz',inst)
    n=sy.hilbert.size; h=st.model.host; fn=h.fn; T=[0.,0]
    call=EX.HostLogPsi.__call__; W=[0.]
    def tfn(x):
        t=time.perf_counter(); r=fn(x); T[0]+=time.perf_counter()-t; T[1]+=len(x); return r
    def tcall(self,x):
        t=time.perf_counter(); r=call(self,x); W[0]+=time.perf_counter()-t; return r
    h.fn=tfn; EX.HostLogPsi.__call__=tcall
    def rep(name,t,k): print(f'{name}: {t/k*1e3:.1f} ms, state {T[0]/k*1e3:.1f}, host wrapper {(W[0]-T[0])/k*1e3:.1f}, rest {(t-W[0])/k*1e3:.1f}; rows {T[1]/k:.0f}',flush=True); T[:]=[0.,0]; W[0]=0.
    for second in [w=='second' for w in which]:
        sa=SC.second_sampler(sy,inst) if second else SC.default_sampler(sy,inst); nc=sa.n_chains; lab='second' if second else 'first'
        vs=nk.vqs.MCState(sa,model=st.model,variables=st.variables,sampler_seed=1,n_samples=nc*2,n_discard_per_chain=0,chunk_size=49152)
        vs.sample(chain_length=2,n_discard_per_chain=0); T[:]=[0.,0]; W[0]=0.
        t=time.perf_counter(); x=np.asarray(vs.sample(chain_length=2,n_discard_per_chain=0)).reshape(-1,n); t=time.perf_counter()-t; rep(lab+' sweep',t,2)
        if second:
            k=SC.own_local_energy_fn(sy,st.model,49152,compact="compact" in which); f=lambda: k(vs.variables,x[:208]); m=208
        else:
            run=SC.netket_blocks(vs,sy.hamiltonian,49152,nc*2); f=(lambda: np.asarray(run())) if run else (lambda: np.asarray(vs.local_estimators(sy.hamiltonian,chunk_size=49152))); m=nc*2
        f(); T[:]=[0.,0]; W[0]=0.; t=time.perf_counter(); f(); rep(lab+' energy',time.perf_counter()-t,m)
    st.close()
