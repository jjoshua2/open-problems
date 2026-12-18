"""Round-trip stored weights and quantify the native proposal cost of the update."""
from verify import *
import time,hashlib
def check(key):
    item=key.split('-')[-1]
    g,v,c=source(item)
    file=root/(key+'.npz')
    if key.startswith('cycle'):c=np.array(json.load(open(root/'data'/('curvature'+item+'.json')))['weight']['v'])
    p=dict(np.load(file))
    assert np.array_equal(c,p['field']) and np.array_equal(g.p,p['base'])
    f=tested.make(instance(g))
    params=json.load(open(root/'data'/(key+'.json')))
    w=np.array(params['v'])
    np.testing.assert_array_equal(w[:len(p['node'])],p['node'])
    x=np.load(cache/('newmode'+key+'.npy'))[:,0].copy()
    new=New(g,w,c)
    fast=New(g,w,c)
    fast.sim=library("fastmode").simulate
    ref=Model(g,v,field=c,fused=True)
    basic=Model(g,v,field=c)
    z=dets(g,x,w,dress)[:,0]
    sg,l=np.array([f(p,q*g.r) for q in x]).T
    assert np.array_equal(z[:,1],sg)
    err=max(max(abs(l-new(x))),max(abs(l-fast(x))));assert err<1.e-7
    ts={k:[] for k in ['fused','original','updated','shared']}
    rng=np.random.default_rng(17)
    for _ in range(21):
        for j in rng.permutation(4):
            fn=[ref,basic,new,fast][j]
            a=time.thread_time_ns()
            fn(x)
            ts[list(ts)[j]].append((time.thread_time_ns()-a)/1.e3/len(x))
    ans=dict(sha256=hashlib.sha256(file.read_bytes()).hexdigest(),err=err,us={k:np.median(v) for k,v in ts.items()})
    print(key,ans,flush=True)
    save('export-'+key,ans)
if __name__=='__main__':
    for q in sys.argv[1:]:check(q)
