"""One-thread, value-only comparisons against the existing full evaluator."""
from check import *
import os
assert os.environ.get('OMP_NUM_THREADS')=='1'
result={}
for item in ['14_90','37_10','74_10','113_10','114_10']:
    g,c,o,s=init(item)
    x=np.load(cache/f'wave{item}.npy')[0,:32,7:].copy()
    v=Fast(g,c,o,s)
    methods={'value':lambda:v(x),'full':lambda:draw(g,c,o,x=x,spec=s)[:,0]}
    err=max(abs(methods['value']()-methods['full']()))
    assert err<1e-7
    t={k:[] for k in methods}
    for j in range(9):
        for key in np.random.default_rng(144+j).permutation(list(t)):
            a=time.perf_counter()
            methods[key]()
            t[key].append((time.perf_counter()-a)*1.e6/len(x))
    result[item]=dict(err=err,runs_us=t,median_us={k:np.median(z) for k,z in t.items()})
    print(item,result[item]['median_us'],flush=True)
save('timing',result)
