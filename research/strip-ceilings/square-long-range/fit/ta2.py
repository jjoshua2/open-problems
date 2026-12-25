import sys; from adj import *
M=Fit(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),4,np.float64); v=M.v0.copy(); rng=np.random.default_rng(0); v[v==0]=.01*rng.normal(size=(v==0).sum()); t=time.time(); e,d,g,tt=M.value(v,M.g0,0); print('energy %.9f'%e,tt)
for k in ((0,0,3),(1,0,2),(1,2,3),(2,3,3)):
    i=M.th.ix[k]; h=1e-5; u=v.copy(); u[i]+=h; w=v.copy(); w[i]-=h; print(k,'%.8f %.8f'%(d[i],(M.value(u,M.g0,0,False)[0]-M.value(w,M.g0,0,False)[0])/2/h),f'{time.time()-t:.0f}s',flush=True)
