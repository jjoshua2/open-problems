import sys,json,time,os,numpy as np,importlib.util; sys.path.insert(0,"/tmp/verifier_fix"); d=sys.argv[1]
from qrec_verify import hamiltonians as HH; import op_verify
S=HH.build(op_verify.load_instance(d+"/instance.json")); sp=importlib.util.spec_from_file_location("hs",d+"/host_state.py"); m=importlib.util.module_from_spec(sp); sp.loader.exec_module(m); f=m.build(d+"/state.npz")
import jax.numpy as jnp
x=np.load(d+"/configs.npz")["x"][:8].astype(np.int8); xp,mels=S.hamiltonian.get_conn_padded(jnp.asarray(x)); xp,mels=np.asarray(xp),np.asarray(mels); print("connected",xp.shape,"nonzero",(mels!=0).sum(1)[:4]); rows=xp.reshape(-1,xp.shape[-1]).astype(np.int8)
t=time.time(); lp=np.asarray(f(rows)).reshape(mels.shape); t=time.time()-t; l0=np.asarray(f(x)); e=(mels*np.exp(lp-l0[:,None])).sum(1); print("rows, different, grouped",f.stats(),"%.2f s for %d samples: %.2f s per sample on 4 cores"%(t,len(x),t/len(x))); print("local energy per site",np.round(e.real/(x.shape[1]//2),4))
