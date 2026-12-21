"""Check the distant sixfold observable after the same marginal subtraction as the axes."""
from common import *
from texture import relative
from concurrent.futures import ProcessPoolExecutor
def compute(job):
    key,L=job
    y=np.load(cache/(key+'.npy'),mmap_mode='r')[:,::3]
    x=y[:,:,7:].reshape(-1,64,2)
    def one(x):
        v=relative(x,L)
        r2=(v*v).sum(-1)
        ids=np.argpartition(r2,6,axis=2)[:,:,:7]
        r,j=np.indices(ids.shape[:2])
        ids=ids[ids!=j[:,:,None]].reshape(*r.shape,6)
        d=v[r[:,:,None],j[:,:,None],ids]
        rad=np.sqrt(np.take_along_axis(r2,ids,axis=2).max(2))
        H=(((d[...,0]+1j*d[...,1])**2/(d*d).sum(-1))**3).mean(2)
        far=(r2>6.6**2)&(r2>(rad[:,:,None]+rad[:,None,:])**2)
        total=far.sum((1,2));mu=(far.sum(2)*H).sum(1)
        corr=(far*(H[:,:,None]*H[:,None,:].conj()).real).sum((1,2))
        return np.column_stack([total,mu.real,mu.imag,corr])
    z=np.vstack([one(x[i:i+80]) for i in range(0,len(x),80)]).reshape(*y.shape[:2],4)
    n,a,b,g=[leave(v.T) for v in z.T]
    raw=g/n;means=(a*a+b*b)/n**2
    np.testing.assert_allclose(err(raw),read('texture'+key)['hex'],atol=1e-12)
    return key,dict(raw=err(raw),meanProduct=err(means),connected=err(raw-means))
if __name__=='__main__':
    L=System(2,30,'fluid').L
    keys=sorted(p.stem[7:] for p in out.glob('texture*.json'))
    with ProcessPoolExecutor(5) as pool:
        table=dict(pool.map(compute,[(k,L) for k in keys]))
    dump('six',table)
    for k,v in table.items():print(k,np.round(np.array(list(v.values()))*1e6,2).tolist())
