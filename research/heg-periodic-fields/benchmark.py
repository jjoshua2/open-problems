"""Single-thread correction timings, in microseconds per draw. Run after build.sh."""
import json
import time
from validate import *


def timing(fn):
    fn()
    runs=[]
    for _ in range(5):
        start=time.perf_counter()
        fn()
        runs.append((time.perf_counter()-start)*1e6/512)
    return round(float(np.median(runs)),3)


def benchmark(item):
    g=Gas(*map(int,item.split('_')))
    c=forecast(g.n,g.r)['primary'] if item in test else source(g.n,g.r)
    x=bank(g,31000)[0,:512,7:].copy()
    y=np.zeros((len(x),g.n*g.d+2))
    def fused():
        lib.layer(ct.c_int(g.d),ct.c_int(g.n),ct.c_int(g.u),ct.c_double(g.L),
                  ct.c_int(len(x)),ct.c_void_p(x.ctypes.data),
                  ct.c_void_p(c.ctypes.data),ct.c_void_p(y.ctypes.data))
    fused()
    z=features(g,x)
    v=np.tanh(z[:,:,0]@c[:-1]+c[-1])
    np.testing.assert_allclose(v,y[:,0],atol=1e-9)
    return dict(fused=timing(fused),full_state_energy=timing(lambda:g.draw(x=x,trial=c)),
                base_energy=timing(lambda:g.draw(x=x)),
                grok_gradient=timing(lambda:features(g,x,True)) if g.d==2 else None)


if __name__=='__main__':
    assert os.environ['OMP_NUM_THREADS']=='1'
    results={item:benchmark(item) for item in ['14_70','26_10','26_30','42_20','42_30','37_20']}
    print(results)
    json.dump(results,open('results/benchmark.json','w'),indent=1)
