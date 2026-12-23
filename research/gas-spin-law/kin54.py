import ctypes as ct,json,numpy as np,sys,time
r=float(sys.argv[1]);n=54;I=ct.c_int;V=ct.c_void_p;D=ct.c_double;CH=int(sys.argv[2]);CNT=int(sys.argv[3])
alt=ct.CDLL('./origins/initial3.so');alt.sample.argtypes=[I,I,I,D,V,I,I,I,I,I,D,V,V,V,V];alt.sample.restype=None
p=np.array(json.load(open('lattice/data/fluid%d.json'%r))[-1]['params'],float);y=np.empty((CH,CNT,7+162));t=time.time()
alt.sample(3,n,n//2,r,p.ctypes.data,777000+int(r),CH,1000,CNT,5,.18*(30/r)**.24*(14/n)**.10,None,y.ctypes.data,None,None)
K=5e5/(n*r*r);jk=lambda a:(a.mean(),a.mean(1).std(ddof=1)/CH**.5)
T=-K*(y[:,:,2]+y[:,:,3]);print(r,'E %.1f+-%.1f'%jk(y[:,:,5]),'T %.1f+-%.1f'%jk(T),'JF %.1f+-%.1f'%jk(K*y[:,:,3]),'avg of both %.1f+-%.1f'%jk((T+K*y[:,:,3])/2),'V %.1f+-%.1f'%jk(y[:,:,4]),'acc',y[:,-1,6].mean(),'t %.0f'%(time.time()-t),flush=True)
