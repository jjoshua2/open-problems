from zigzag import *
from state import make,lattice
def run(d,r,order):
    if order in ('zigzag','half','block'):s,_=zig(r,order)
    else:s=System(d,r)
    f=make(d,r,order);a,L,U=lattice(d,order)
    y=np.load(cache/(s.tag+'.npy'),mmap_mode='r')
    z=y[:10,3,7:].reshape(-1,s.n,d);vals=np.array([f(x) for x in z])
    assert np.all(vals[:,0]==y[:10,3,1])
    err0=np.max(abs(vals[:,1]-y[:10,3,0]));assert err0<1.e-7
    def check(fun,B):
        ref=fun(z[0]);v=np.array([fun(z[0]+b) for b in B])
        assert np.all(v[:,0]==ref[0])
        return np.max(abs(v[:,1]-ref[1]))
    period=check(f,U);assert period<1e-7
    a=z[0].copy();a[[1,3]]=a[[3,1]]
    assert f(a)[0]==-vals[0,0]
    grid=4
    g=make(d,r,order,grid)
    invariant=check(g,U/grid);assert invariant<1e-7
    return dict(log=err0,period=period,grid=invariant)
if __name__=='__main__':
    table={k+str(d):run(d,r,k) for d,r,k in [(3,90,'crystal'),(2,30,'crystal'),(2,37,'zigzag'),(2,30,'half'),(2,37,'block')]}
    print(table);(dest/'portable.json').write_text(json.dumps(table,indent=1))
