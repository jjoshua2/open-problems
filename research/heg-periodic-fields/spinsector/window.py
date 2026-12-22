"""Transport the projected singlet over rs. Include gradient of the spin norm in the IBP."""
from deep import *
def differential(x,cell,q,t):
    n=x.shape[-1]//2
    theta,J=angles(x,cell,q,t);s=np.sin(theta);c=np.cos(theta);g=angular(n,False)
    A=g[:,0,None]+1j*(s[:,None]*g[:,1,None]+c[:,None]*g[:,2,None])
    w=A.prod(2)*g[:,3];v=1j*(c[:,None]*g[:,1,None]-s[:,None]*g[:,2,None])/A
    grad=np.einsum('ij,ijk->ik',(v*w[:,:,None]).sum(1).real,J)
    return w.real.sum(1),grad/w.real.sum(1)[:,None]
def window(key):
    rec=load('deep'+key);t=np.array(rec['t']);q=np.array(rec['q']);p=np.array(load(key)['p'])
    y=bank('race'+key);n=128;cell=fc.L;x=np.ascontiguousarray(y[:,:,7:]).reshape(-1,2*n)
    g=np.concatenate([differential(x[i:i+64],cell,q,t)[1] for i in range(0,len(x),64)])
    a=x[0];v=np.random.default_rng(79).normal(size=2*n)
    z=differential(np.array([a+.00001*v,a-.00001*v]),cell,q,t)[0]
    fd=abs(np.log(z[0]/z[1])/.00002-g[0]@v);assert fd<1.e-7,fd
    f=np.empty((*y.shape[:2],3,257));g=g.reshape(*y.shape[:2],256)
    tr.slope(128,len(x),128,cell.ctypes.data,p.ctypes.data,x.ctypes.data,f.ctypes.data)
    w,b,h,_=np.load(cache/('deep'+key+'.npy')).transpose(2,0,1)
    out={}
    for r in range(30,34):
        K=5.e5/128/r**2;u=np.r_[r-32,[np.sqrt(r/32)-1]*2]@f
        wt=np.exp(2*(u[:,:,0]-u[:,:,0].mean()));d=u[:,:,1:]
        e=y[:,:,2]*(32/r)**2+y[:,:,4]*(32/r)+K*(d*d).sum(2)
        a=leave(wt*e)/leave(wt);cost=K*(b/w+(d*g).sum(2))
        E=leave(wt*w*(e+cost))/leave(wt*w)
        if r==32:assert abs(E[0]-rec['E'][0])<1.e-7
        assert abs(a[0]-load('trend'+key)['rows'][str(r)]['E'][0])<1.e-6
        out[r]=dict(E=err(E),cost=err(E-a),ess=(wt*w).mean()**2/((wt*w)**2).mean(),spin=err(leave(wt*h)/leave(wt*w)))
    print(key,fd,[np.round(v['cost'],4) for v in out.values()],flush=True)
    save('window'+key,dict(rows=out,fd=fd,target=1-int(key[-1])))
if __name__=='__main__':
    for k in sys.argv[1:]:window(k)
