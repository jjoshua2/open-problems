from verify import *
import square74
def smoke(file):
    key=file.stem
    item=key.split('-')[1]
    p=dict(np.load(file))
    g=init(item)[0] if item.startswith('74') else source(item)[0]
    x=np.random.default_rng(385).uniform(-g.L/2,g.L/2,(16,g.n*g.d))
    if g.n==74:
        f=square74.make(74,g.r)
        fn=Fast(g,p['coeff'],2,None)
        native=ct.CDLL('./modes/long.so')
        native.fast.argtypes=lib.fast.argtypes;native.fast.restype=None
        a=np.zeros(len(x))
        native.fast(2,74,37,*fn.args,len(x),x.ctypes.data,a.ctypes.data)
    else:
        f=tested.make(instance(g))
        v=np.zeros(23);v[:len(p['node'])]=p['node']
        fn=New(g,v,p['field'])
        a=fn(x)
        fn.sim=library('fastmode').simulate
        np.testing.assert_allclose(fn(x),a,rtol=0,atol=1e-6)
    b=np.array([f(p,g.r*y)[1] for y in x])
    print(key,max(abs(b-a)),flush=True)
    np.testing.assert_allclose(b,a,atol=1e-6,rtol=0)
if __name__=='__main__':
    for f in sorted(root.glob('*.npz')):smoke(f)
