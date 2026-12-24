import sys,os,time,json,numpy as np,ctypes; sys.path.insert(0,'/home/claude/ext/verifier'); import jax; jax.config.update('jax_enable_x64',True)
import importlib.util as iu
from qrec_verify import instance as I, hamiltonians as HH
pk_=sys.argv[1]; inst=json.load(open(pk_+'/instance.json'))
import netket as nk
try: 
    S=HH.build(inst)
except Exception as e: print([n for n in dir(HH) if not n.startswith('_')],[n for n in dir(I) if not n.startswith('_')]); raise
sp=iu.spec_from_file_location("pk",pk_+"/host_state.py"); pk=iu.module_from_spec(sp); sp.loader.exec_module(pk); libs=[]; ol=pk.library
def lib(): l=ol(); libs.append(l); return l
pk.library=lib; lp=pk.build(pk_+"/state.npz"); x=np.load(pk_+'/configs.npz')['x'][:32]; t=time.time(); xp,m=S.hamiltonian.get_conn_padded(x); xp=np.asarray(xp); m=np.asarray(m); print('conn',xp.shape,time.time()-t,'nonzero',(m!=0).sum(1).mean()); f=xp.reshape(-1,x.shape[1]); k=np.flatnonzero(m[0]!=0); print('order of nonzero rows',k[:12],k[-3:]); d=(xp[0]!=x[0]).sum(1); print('zero rows equal x',(d[m[0]==0]==0).mean())
cl=[c for c in lp.__closure__ if isinstance(c.cell_contents,ctypes.c_void_p)][0].cell_contents; o=(ctypes.c_long*3)()
for q in range(3): t=time.time(); lp(f); t=time.time()-t; p=list(o); libs[0].host_stats(cl,o); print('rows',len(f),'s',round(t,2),'per sample core ms',t*4/32*1e3,'full,step,near',[a-b for a,b in zip(o,p)])
