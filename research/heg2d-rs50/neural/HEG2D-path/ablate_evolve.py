# SPDX-License-Identifier: Apache-2.0
"""Three-body truncation, and a control that leaves the baseline nodes fixed."""
from compare_evolve import *

def static(row):
    x,u,v,e,w,log=row
    fields=[]
    for j in range(8):
        U,g,h,_=kernel(x,v,2.)
        fields.append((U,g,h))
        x=x+1.5*g.reshape(x.shape)
    f=np.zeros((len(x),2))
    r=np.zeros((len(x),52,2))
    for j,(U,g,h) in reversed(list(enumerate(fields))):
        r+=1.5*h@r
        q=int(j>0)
        f[:,q]-=4*U/(7 if j else 1)
        r[:,:,q]-=768*np.pi**2*g/(7 if j else 1)
    return log,f,e,(2e6/DEN)*((u-v)[:,None]@r)[:,0],(1e6/DEN)*(r.transpose(0,2,1)@r)
def jobstatic(t):
    s,i=t
    return parts(block(loadrow(s),slice(i,i+1200)),static,48)
def rows(pool,seeds,typ):
    if typ=='force':
        yield from batches(pool,seeds,[*cfg('path')['spec'],True])
    else:
        jobs=pool.map(jobstatic,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            yield tuple(map(np.concatenate,zip(*(next(jobs) for _ in range(8)))))
def truncate(z):
    l,F,e,h,Q=z
    return l,F[:,::2],e,h[:,::2],Q[:,::2,::2]
def measure(pool,typ,seeds):
    zs=list(rows(pool,trainids,typ))
    for s,z in zip(trainids,zs):
        np.savez_compressed(out/f'fit_{typ}_{s}.npz',**dict(zip('lFehQ',z)))
    a=fit(zs,.001)
    params={typ:a.tolist()}
    if typ=='force':
        params['leading']=fit(list(map(truncate,zs)),.001).tolist()
    print(params,flush=True)
    (out/f'{typ}.json').write_text(json.dumps(params,indent=2))
    for s,z in zip(seeds,rows(pool,seeds,typ)):
        path=np.load(out/f'path_{s}.npz')['path']
        extra=np.load(out/f'{s}.npz')['extra'] if s in direct else 0
        d={}
        for name,a in params.items():
            if name=='leading':a=[a[0],0,a[1]]
            r=objective(np.array(a),z,False).reshape(24,400,2)
            r[:,:,0]-=extra
            d[name]=r
        if typ=='force':
            y=objective(np.r_[cfg('path')['a'],0],z,False).reshape(24,400,2)
            y[:,:,0]-=extra
            np.testing.assert_allclose(y,path,atol=1.e-8,rtol=0)
        np.savez_compressed(out/f'{typ}_{s}.npz',**d)
        print(s,typ,[pair(r,path) for r in d.values()],flush=True)
if __name__=='__main__':
    with ProcessPoolExecutor(4) as pool:
        for tag in ['static','force']:measure(pool,tag,direct[:2]+new)
