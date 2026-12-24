import sys,os,time,numpy as np,ctypes,importlib.util as iu
sp=iu.spec_from_file_location("pk","pk32/host_state.py"); pk=iu.module_from_spec(sp); sp.loader.exec_module(pk); import pbf
libs=[]; ol=pk.library
def lib(): l=ol(); libs.append(l); return l
hs=[]; pk.library=lib; lp=pk.build("pk32/state.npz"); 
st,d=pbf.load("runs/k2_avg.npz"); g=st.geo; L=g.L; rng=np.random.default_rng(1); nc=64; x=d["x"][:nc].copy(); to=lambda c: np.concatenate([(c>>1)&1,c&1],1).astype(np.int8)
y=to(x); v=lp(y).real; t=time.time(); c0=os.times(); acc=0; n=300
import inspect
for k in range(n):
    z=x.copy(); ok=np.ones(nc,bool)
    for q in range(nc):
        while 1:
            i=rng.integers(L); j=g.nn[i,rng.integers(4)]; b=1<<rng.integers(2)
            if rng.random()<.25: b=3
            m=(z[q,i]^z[q,j])&b
            if m and (b!=3 or (z[q,i] in(1,2) and z[q,j] in(1,2))): break
        z[q,i]^=m; z[q,j]^=m
    if k==20: T0=time.time(); tt=0; acc=0; ca=os.times()
    a=time.time(); w=lp(to(z)).real; b_=time.time()
    if k>=20: tt+=b_-a
    A=rng.random(nc)<np.exp(2*(w-v)); x[A]=z[A]; v[A]=w[A]; acc+=A.sum()
cb=os.times(); print('ms per call',tt/(n-20)*1e3,'accept',acc/(n-20)/nc,'cpu/wall',(cb.user-ca.user)/(time.time()-T0))
cl=[c for c in lp.__closure__ if isinstance(c.cell_contents,ctypes.c_void_p)][0].cell_contents; o=(ctypes.c_long*3)(); libs[0].host_stats(cl,o); print('full,step,near',list(o))
