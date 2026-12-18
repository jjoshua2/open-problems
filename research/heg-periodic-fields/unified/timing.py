"""Single-thread native times on the same rows, both value and full local energy."""
from spin import *
import os
assert os.environ['OMP_NUM_THREADS']=='1'
g,c,s,v,p,fn=setup(90)
u=spinvec(90);f=spinfn(g,u)
x=np.load(cache/'sx90.npy',mmap_mode='r')[:,0].copy()
def full(spin):
    a=g.draw(x=x) if spin else g.draw(x=x,spec=s)
    z=calc(g,x,u) if spin else trace(g,p,s,v,x)
    e=a[:,5]-5e5/14/90**2*(z[:,1]+((2*a[:,6:]+z[:,2:])*z[:,2:]).sum(1))
    return a[:,0]+z[:,0],e
func={'free_value':lambda:fn(x),'spin_value':lambda:f(x),'free_full':lambda:full(False),'spin_full':lambda:full(True)}
for k in ['free','spin']:
    np.testing.assert_allclose(func[k+'_value'](),func[k+'_full']()[0],atol=1e-8,rtol=0)
np.testing.assert_allclose(full(True)[1],np.load(cache/'se90.npy')[:,0],atol=1e-7,rtol=0)
runs={k:[] for k in func}
for j in range(13):
    for k in np.random.default_rng(89+j).permutation(list(func)):
        start=time.perf_counter();func[k]();runs[k].append((time.perf_counter()-start)*1.e6/len(x))
med={k:np.median(q) for k,q in runs.items()}
print(med)
record('timing',dict(median_us=med,runs_us=runs))
