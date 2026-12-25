"""Energy variance of a large matrix product state from perfect samples (block sampler). No <H^2> contraction."""
import os; os.environ.update(JAX_PLATFORMS="cpu", CUDA_VISIBLE_DEVICES="", JAX_SKIP_CUDA_CONSTRAINTS_CHECK="1")
import sys,json,time,numpy as np; sys.path.insert(0,'/tmp/vblocks')
import jax; jax.config.update('jax_enable_x64',True)
from qrec_verify import mps as M, mps_blocks as B
path,inst,E,n=sys.argv[1:5]; inst=json.load(open(inst)); m=M.load(path,inst); mpo=M.build_mpo(inst,m.order); p=B.Plan(m.tensor,m.n_sites,mpo.W,m.basis); v=[]
for s in range(8):
    r=M.sampling_check(inst,m,float(E),int(n)//8,100+s,plan=p); v.append(r['sample_variance_total']); 
print(json.dumps(dict(path=path,E=float(E),var=float(np.mean(v)),err=float(np.std(v,ddof=1)/8**.5),n=int(n))))
