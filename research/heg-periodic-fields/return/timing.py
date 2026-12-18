"""Per-configuration CPU time for full value, gradient and energy, not MCMC."""
from targets import *
import os
assert os.environ['OMP_NUM_THREADS']=='1'
results={}
for item in ('37_10','74_10','113_10','114_10'):
    g,y=dataset(item)
    m=json.load(open(root/f'checks/shells_{item}.json'))['coeff']
    x=y[0,:32,7:].copy()
    c=np.array(m['joint'])
    local=np.r_[m['local'][:32],m['local'][-1]]
    fn={'base':lambda:g.draw(x=x),'local':lambda:draw(g,local,2,x=x),'joint':lambda:draw(g,c,2,x=x)}
    runs={k:[] for k in fn}
    for i in range(10):
        for name in np.random.default_rng(i).permutation(list(fn)):
            start=time.perf_counter()
            fn[name]()
            runs[name].append((time.perf_counter()-start)*1e6/len(x))
    results[item]={k:dict(median=float(np.median(v[1:])),us=v[1:]) for k,v in runs.items()}
    print(item,[round(v['median'],2) for v in results[item].values()],flush=True)
json.dump(results,open(root/'checks/timing.json','w'),indent=1)
