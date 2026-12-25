import sys,os,json,time,numpy as np
sys.path.insert(0,sys.argv[4]); import netket as nk, qrec_verify.score as Q
from qrec_verify import external as EX, hamiltonians as Hm
inst=json.load(open(sys.argv[5])); os.environ['QMBL_STATE_BACKEND']=sys.argv[1]; os.environ['QMBL_BUILD_DIR']='/tmp/e2eb'; os.makedirs('/tmp/e2eb',exist_ok=True)
st=EX.load_state('python:host_state.py:build','state.npz',inst); sy=Hm.build(inst); sa=Q.fermion_sampler(sy,int(sys.argv[2])); t=time.time()
vs=nk.vqs.MCState(sa,model=st.model,variables=st.variables,sampler_seed=5,n_samples=sa.n_chains,n_discard_per_chain=0)
x=np.asarray(vs.sample(chain_length=int(sys.argv[3]))); print(sys.argv[1],'sampled',round(time.time()-t),'s',flush=True); flat=x.reshape(-1,x.shape[-1])[-int(sys.argv[2]):]
l=np.asarray(vs.log_value(flat)); s2=nk.vqs.MCState(sa,model=st.model,variables=st.variables,n_samples=sa.n_chains); s2._samples=flat.reshape(sa.n_chains,1,-1); e=np.asarray(s2.local_estimators(sy.hamiltonian).data).ravel(); print('energies',round(time.time()-t),'s', st.host.n_calls, st.host.n_configs,st.info)
np.savez(f'e2e_{sys.argv[1]}.npz',x=x,l=l,e=e); st.close()
