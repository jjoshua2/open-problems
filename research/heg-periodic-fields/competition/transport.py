"""Exact fixed-node reweighting at a different rs, including the change of Hamiltonian."""
from compete import *
import forecast128 as fc
from scipy.optimize import minimize
slope=ct.CDLL('./competition/trends.so').slope
slope.argtypes=[I,I,I,V,V,V,V];slope.restype=None
def process(key):
    meta=load(key);y=bank('race'+key);n=(y.shape[-1]-7)//2
    p=np.array(meta['p'] if n==128 else meta['history'][-1]['p'])
    L=np.ascontiguousarray(fc.L if n==128 else 8*fc.a)
    x=np.ascontiguousarray(y[:,:,7:]);out=np.empty((*x.shape[:2],3,2*n+1))
    slope(n,x.shape[0]*x.shape[1],int(p[99]),L.ctypes.data,p.ctypes.data,x.ctypes.data,out.ctypes.data)
    V=out[:,:,:,0];V=V-V.mean((0,1))
    A=out[:,:,:,1:]@out[:,:,:,1:].transpose(0,1,3,2)
    # Directional finite differences on a configuration from each cell.
    u=np.random.default_rng(57).normal(size=2*n);a=x[0,0];h=1.e-5
    z=np.array([a+h*u,a-h*u]);b=np.empty((2,3,2*n+1))
    slope(n,2,int(p[99]),L.ctypes.data,p.ctypes.data,z.ctypes.data,b.ctypes.data)
    check=max(abs((b[0,:,0]-b[1,:,0])/(2*h)-out[0,0,:,1:]@u))
    assert check<1.e-5
    ret=dict(fd=check,rows={})
    for r in [30,31,32,33]:
        e=(32/r)**2*y[:,:,2]+(32/r)*y[:,:,4];K=5.e5/n/r**2
        def calc(v):
            t=np.r_[r-32,v]
            w=np.exp(2*V@t);E=e+K*((A@t)@t)
            return w,E
        def jack(v):
            w,E=calc(v)
            return leave(w*E)/leave(w),w.mean()**2/(w*w).mean()
        h=np.sqrt(r/32)-1
        amp,ess=jack([h,h]);const,_=jack([0.,0.])
        # Differential optimization at 32 shared by nearby densities. Profile only incremental shape.
        # Fit density response with the reference energy gradient subtracted to suppress score noise.
        ref=y[:,:,5]
        def diff(v):
            w,F=calc(v)
            cost=(F*w).mean()/w.mean()-ref.mean()-2*((ref-ref.mean())*(V[:,:,1:]@v)).mean()
            return cost+.1*(v@v)
        opt=minimize(diff,[h,h],bounds=[(-.085,.085)]*2).x
        adj,ess2=jack(opt)
        ret['rows'][str(r)]=dict(E=err(amp),ess=ess,scaled=err(leave(e)),delta=err(amp-leave(e)),cusp=err(const),
                                  coeff=opt,relaxed=err(adj),ess2=ess2)
    save('trend'+key,ret)
    print(key,[round(v['E'][0],2) for v in ret['rows'].values()],round(ret['rows']['30']['ess'],3),flush=True)
if __name__=='__main__':
    for key in sys.argv[1:]:process(key)
