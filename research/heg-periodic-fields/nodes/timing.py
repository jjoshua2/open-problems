"""Time CPU proposal log values on one thread at equal batch size."""
from stable import *
assert os.environ['OMP_NUM_THREADS']=='1'
ans={}
for item in ['14_90','26_30']:
    g=Gas(*map(int,item.split('_')))
    v=weights(item)
    x=np.load(cache/f'nwalk{item}.npy')[:,0].copy()
    ref=spinfn(g,getj(g)) if g.d==3 else Fast(g,getj(g),6,None)
    np.testing.assert_allclose(ref(x),Model(g,zero)(x),rtol=0,atol=1e-8)
    f={'old':ref,'joint':Model(g,v),'fused':Model(g,v,fused=True),'one':Model(g,np.r_[v[:14],-.03,0.,0.])}
    err=max(abs(f['joint'](x)-f['fused'](x)))
    assert err<1e-8
    runs={k:[] for k in f}
    for j in range(16):
        for k in np.random.default_rng(512+j).permutation(list(f)):
            t=time.perf_counter()
            f[k](x)
            if j:runs[k].append((time.perf_counter()-t)*1e6/len(x))
    med={k:np.median(v) for k,v in runs.items()}
    ans[item]=dict(error=err,median_us=med,runs=runs)
    print(item,med)
store('timing',ans)
