"""Collect exact response basis and its Hamiltonian images on the frozen Hubbard state."""
import ctypes as ct
import hashlib
import json
import sys
import time
from pathlib import Path
import numpy as np
u, seed, chains, count, burn = map(int, sys.argv[1:6])
path=Path(str(u))
sys.path.insert(0,str(path.resolve()))
import host_state as host

d=dict(np.load(path/'state.npz'))
lib=host.library()
L=int(d['L'])
N=int(d['N'])
assert (L,N,int(d['U'])) == (64,56,u)
p=host.Pars()
p.L,p.N,p.KB,p.U,p.t2=L,N,d['nbB'].shape[1],float(d['U']),float(d['t2'])
d['Phi']=np.zeros((2*L,N))
ptr=ct.c_void_p
C,D=ct.c_int,ct.c_double
keep=[]
def P(x,typ=None):
    a=np.ascontiguousarray(x,typ)
    keep.append(a)
    return ptr(a.ctypes.data)
for name in ('nn','nbB','dg'):
    setattr(p,name,P(d[name],np.int32))
for name in host.KEYS+tuple(q for q in host.SIGNS if q in d):
    setattr(p,name,P(d[name],np.float64))
r=host.RPar()
r.ns,r.nsh,r.ncl=d['nbS'].shape[1],int(d['nsh']),int(d['ncl'])
for k in ('nbS','shS','ycl'):
    setattr(r,k,P(d[k],np.int32))
for k in host.RKEYS:
    setattr(r,k,P(d[k],np.float64))
pars=(ct.byref(p),P(d['F'],float),ct.byref(r))
w=d['coef'].size
rng=np.random.default_rng(seed)
x=np.zeros((chains,L),np.int8)
for a in x:
    for bit in (1,2):
        a[rng.choice(L,N//2,replace=False)]+=bit
states=rng.bit_generator.random_raw((chains,4))
data=np.zeros((count,chains,L),np.int8)
info=np.zeros(3)
start=time.process_time()
el=np.empty((count,chains))
log=np.empty_like(el)
ret=lib.wrun(*pars,P(d['coef'],float),D(float(d['c0'])),C(chains),P(x),P(states),C(burn),C(count),C(2),
             D(.35),D(.05),C(40),P(data),P(el) if count<32 else None,P(log),P(info))
print('chains',info,ret,'cpu',time.process_time()-start,flush=True)
assert ret==0 and info[2]==0
n=count*chains
x=np.ascontiguousarray(data.swapaxes(0,1).reshape(n,L))
f=np.zeros((n,w))
h=np.zeros_like(f)
e=np.zeros(n)
l=np.zeros(n)
sign=np.zeros(n,np.int32)
ret=lib.wfeat(*pars,C(n),P(x),P(f),P(h),P(e),P(l),P(sign))
assert ret==0
factor=float(d['c0'])+f@d['coef']
energy=(e*float(d['c0'])+h@d['coef'])/factor
err=float(max(abs(energy-el.T.ravel()))) if count<32 else None
ldiff=float(max(abs(l+np.log(abs(factor))-log.T.ravel())))
print('basis',energy.mean()/L,err,ldiff,'cpu',time.process_time()-start,flush=True)
assert (err is None or err < .001) and ldiff<1e-5
fixture=np.load(path/'configs.npz')
reference=host.build(str(path/'state.npz'))
check=float(np.max(np.abs(np.exp(reference(fixture['x'])-fixture['logpsi'])-1)))
assert check<1.e-7
stats=dict(U=u,chains=chains,count=count,thin=2,burn=burn,seed=seed,accept=info[0],
           drift=info[1],energy_error=err,log_error=ldiff,fixture=check,cpu=time.process_time()-start,
           sha256=hashlib.sha256((path/'state.npz').read_bytes()).hexdigest())
np.savez(f'{u}-{seed}.npz',f=f,h=h,e=e,factor=factor,el=energy,x=x,info=json.dumps(stats))
