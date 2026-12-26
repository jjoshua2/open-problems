import numpy as np, itertools, h5py, json
Lx,Ly,n,U=3,4,5,8.; N=12
st=[c for c in itertools.combinations(range(N),n)]; m=len(st)
d=np.load('/tmp/mv/hub_ed.npz'); w=d['w']; V=d['V']
f=h5py.File('/tmp/mv/tp_Hub_3x4.h5','r')
order=list(f['site_order'][:]); ns=f.attrs['n_sites']
T=[f['tensors'][str(i)][:] for i in range(ns)]
v=T[0]
for i in range(1,ns): v=np.tensordot(v,T[i],axes=([-1],[0]))
v=v.reshape([4]*ns)/np.sqrt(np.sum(v.reshape([4]*ns)**2))
A=np.zeros((m,m))
for iu,u in enumerate(st):
    us=set(u)
    for idd,dd in enumerate(st):
        ds=set(dd)
        es=[(1 if s in us else 0)+2*(1 if s in ds else 0) for s in range(N)]
        idx=[es[order[p]] for p in range(ns)]
        a=v[tuple(idx)]
        if a==0: continue
        cnt=sum(1 for i in us for j in ds if i>j)
        if cnt%2: a=-a
        A[iu,idd]=a
cs=np.array([(V[:,k].reshape(m,m)*A).sum() for k in range(V.shape[1])])
wgt=cs**2
print('eps spectrum of residual contamination (chi240 state, exact gap 0.0282, var 0.0361):')
print(' n   eps_n      w_n        contrib to gap w*eps')
for k in range(24):
    print(f"{k:2d}  {w[k]-w[0]:8.4f}  {wgt[k]:.3e}   {(wgt[k]*(w[k]-w[0])):+.3e}")
x=1-wgt[0]
lo_gap=np.sum(wgt*(w[:24]-w[0])); lo_var=np.sum(wgt*(w[:24]-w[0])**2)
print(f"total contamination weight x={x:.5f}; captured in first24: {wgt[1:24].sum():.5f}")
print(f"gap from first24 {lo_gap:.5f} of 0.0282 total ({100*lo_gap/0.0282:.1f}%); var-ish first24 {lo_var:.5f} of 0.0361")
print(f"implied: mean eps of contamination (gap-weighted) must total 0.0282/{x:.4f} = {0.0282/x:.2f}")
json.dump({'eps':(w[:24]-w[0]).tolist(),'w':wgt[:24].tolist()},open('/tmp/mv/hub_spectrum.json','w'))
