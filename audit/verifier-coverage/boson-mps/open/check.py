import sys,ctypes,numpy as np,time; sys.path[:0]=['/home/claude/verifier']
from qrec_verify import mps as MPS, mps_blocks as B, mps_bosons as MB, instance as I
inst=I.load('HubbardHolstein/chain_504_A_e504_U5_w5_g2.23607'); f=MPS.load(sys.argv[1]+'.h5',inst); mpo=MPS.mpo_for(inst,f)
g=MB.charge_groups(f.basis,f.order,f.local_dims); t=time.time()
p=B.Plan(f.tensor,f.n_sites,mpo.W,g,need_charge=True); r=B.contract(p); print('E',r['value'],r['value']/504,time.time()-t)
S=B.Sampler(p); idx=S.sample(200,np.random.default_rng(0)); m=MB.RowMap(inst,f.basis,f.order); x=m.to_netket(idx)
from qrec_verify import bosons as BO
near=[c[0] for c in BO.connections(inst,x[0])]; near=np.array(near,np.int8); print('conn',len(near))
lib=ctypes.CDLL('./libstate.so'); print(lib.qmbl_init((sys.argv[1]+'.bin').encode()))
def lp(x):
    x=np.ascontiguousarray(x); re=np.empty(len(x)); im=np.empty(len(x)); P=ctypes.POINTER(ctypes.c_double)
    lib.logpsi(x.ctypes.data_as(ctypes.POINTER(ctypes.c_int8)),len(x),x.shape[1],re.ctypes.data_as(P),im.ctypes.data_as(P)); return re,im
for y in (x,near):
    i,s=m.to_chain(y); a=S.amplitudes(i)*s; t=time.time(); re,im=lp(y); t=time.time()-t
    ref=np.sign(a)*np.exp(np.log(abs(a)+1e-300)); q=re-np.log(np.abs(a)+1e-320); ok=np.abs(a)>1e-280*0
    big=np.isfinite(re)&(a!=0); c=(re[big]-np.log(np.abs(a[big]))); print('spread',np.ptp(c),'sign',np.unique(np.cos(im[big])*np.sign(a[big])),'zeros agree',np.array_equal(a==0,~np.isfinite(re)),(a==0).sum(),'us/row',t/len(y)*1e6)
pr=np.random.default_rng(1).permutation(len(near)); a1=lp(near)[0]; a2=np.empty_like(a1); a2[pr]=lp(near[pr])[0]; a3=np.array([lp(near[k:k+1])[0][0] for k in range(50)]); print('bitwise',np.array_equal(a1,a2),np.array_equal(a1[:50],a3))
