from sampler import *
import os
field=ct.CDLL('./compact.so' if os.getenv('COMPACT') else './field.so')
field.compute.restype=None
field.compute.argtypes=[ct.c_int]*3+[ct.c_double,ct.c_int]+[ct.c_void_p]*3+[ct.c_double]
def reference(g):
 z=g.z;c=z['c3'];d=g.d
 out=np.zeros((3,7,3))
 if d==3:
    ls=[1,2,3,4];w=z['w_frac']*g.L/2;v=c[:12,None]*np.ones(3)
    if len(c)==36:v+=c[12:24,None]*[1,0,-1]+c[24:,None]*[1,-1,1]
 else:
    ls=[1,2,3,4,6];w=np.array([1.2,2.,3.])
    if len(c)==18:
        assert not c[::6].any()
        c=c.reshape(3,6)[:,1:].flatten()
    v=c[:15,None]*np.ones(3)
    if len(c)==60:v+=c[15:].reshape(-1,3)[:,[0,2,1]]
 out[:,ls,:]=-2*v.reshape(3,-1,3)/g.n/w[:,None,None]**(2*np.array(ls)[None,:,None])
 return out
def features(g,x,ref=False):
 x=np.ascontiguousarray(x.reshape(-1,g.n*g.d),dtype=float)
 y=np.zeros((len(x),1 if ref else 55,1+g.n*g.d))
 p=reference(g) if ref else None
 if ref and g.d==2:
    field.fast2(ct.c_int(g.n),ct.c_int(g.u),ct.c_double(g.L),ct.c_int(len(x)),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_void_p(p.ctypes.data))
 else:
    field.compute(g.d,g.n,g.u,g.L,len(x),x.ctypes.data,y.ctypes.data,p.ctypes.data if ref else None,float(g.z.get("r0_frac",0))*g.L/2)
 if ref and "cext" in g.z:
    ce=np.ascontiguousarray(g.z["cext"],dtype=float)
    field.extension(ct.c_int(g.n),ct.c_double(g.L),ct.c_int(len(x)),ct.c_void_p(x.ctypes.data),ct.c_void_p(y.ctypes.data),ct.c_void_p(ce.ctypes.data))
 return y
def check(g):
 z=np.load(g.path.replace('params','configs'))
 x=z['x'].reshape(-1,g.n*g.d)/g.r
 y=g.draw(x=x)
 t=features(g,x,True)[:,0,0]
 print(g.path,'max error log,sign',abs(y[:,0]+t-z['logpsi'].real).max(),abs(y[:,1]-np.cos(z['logpsi'].imag)).max(),flush=True)
 dx=np.eye(x.shape[1])*1e-5
 for ref in [False,True]:
    a=features(g,x[:1],ref)[0,:,1:]
    b,c=[features(g,x[0]+s*dx,ref)[:,:,0].T for s in [1,-1]]
    print('gradient',ref,abs(a-(b-c)/2e-5).max())
def bank(g,seed):
 return np.load(f'../banks/{g.n}_{g.r}_{seed}.npy')
def chunks(y,b=1024):
 flat=y.reshape(-1,y.shape[-1])
 for i in range(0,len(flat),b):yield flat[i:i+b]
def metrics(g,y):
 G=0;f=[];e=y[:,:,5].flatten();de=e-e.mean()
 for chunk in chunks(y):
    z=features(g,chunk[:,7:])
    f.append(z[:,:,0].copy())
    a=z[:,:,1:].transpose(0,2,1).reshape(-1,55)
    G+=a.T@a
 F=np.vstack(f);mu=F.mean(0);F-=mu
 K=G*1e6/g.n/g.r**2/len(F)
 H=4*(F.T*de)@F/len(F)
 b=2*F.T@de/len(F)
 return K,H,b,mu
def fit(m,lam=.003,ids=None,hess=.5):
 K,H,b,mu=m
 I=np.arange(55) if ids is None else np.array(ids)
 A=K+H*hess+lam*np.diag(K.diagonal())
 c=np.zeros(len(b))
 c[I]=-np.linalg.solve(A[np.ix_(I,I)]+1e-13*np.eye(len(I)),b[I])
 return c
def delta(g,y,coef,mu):
 ans=[]
 for a in chunks(y):
    z=features(g,a[:,7:])
    t=(z.transpose(0,2,1)@coef).transpose(0,2,1)
    t[:,:,0]-=mu@coef
    # smooth bound on total amplitude change
    t[:,:,0]=np.tanh(t[:,:,0])
    t[:,:,1:]*=1-t[:,:,:1]**2
    h=features(g,a[:,7:],True)
    t=np.concatenate([h,t],1)
    ans.append(np.stack([t[:,:,0],np.sum(t[:,:,1:]**2,2)*5e5/g.n/g.r**2],2))
 return np.concatenate(ans).reshape(*y.shape[:2],-1,2)
def score(y,d):
 e=y[:,:,5,None];w=np.exp(2*d[:,:,:,0]);t=e+d[:,:,:,1]
 a=w.mean(1);b=(w*t).mean(1);val=b.sum(0)/a.sum(0)
 omit=(b.sum(0)-b)/(a.sum(0)-a)
 def se(z):return np.std(z,axis=0)*np.sqrt(len(z)-1)
 return e.mean()-val,se(omit-(e.mean(1).sum(0)-e.mean(1))/(len(e)-1)),val[0]-val,se(omit[:,0:1]-omit),w.mean((0,1))**2/(w*w).mean((0,1))
if __name__=='__main__':
 for item in sys.argv[1:]:
    g=Gas(*map(int,item.split('_')));check(g)
    y=bank(g,21000);m=metrics(g,y[:,:1024]);np.savez('../banks/'+item+'_metric',*m)
    c=np.stack([fit(m,lam,hess=h) for h in [0,.5,1] for lam in [.0001,.003,.03]],1)
    d=delta(g,y[:,1024:],c,m[-1])
    print(item,'ref then 9 tests',np.array(score(y[:,1024:],d)).round(3),flush=True)
