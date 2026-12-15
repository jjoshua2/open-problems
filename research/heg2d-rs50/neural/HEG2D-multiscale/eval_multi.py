# SPDX-License-Identifier: Apache-2.0
"""Score all frozen models at the same points. No energy labels enter the moment solve."""
from path_multi import *
from design_multi import solve,moments
from replay_triads import pair
import sys
def primary():
    z=moments()
    fitted=np.load(root/'match.npz')
    models={k:fitted[k] for k in ['linear','match','energy']}
    np.testing.assert_allclose(models['linear'],solve(z,17,.01,'moment'),atol=1.e-10)
    models.update(free=solve(z,17,.01),static=solve(z,17,.01,'static'),
                  wide=solve(z,38,.01,'moment'),repeat=base)
    return models
def shared(row,t):
    x,u,v,e,w,log=row
    a=np.stack([t[k][:M] for k in ('linear','match','energy')])
    p=t['linear'][M:]
    assert all(np.array_equal(t[k][M:],p) for k in ('match','energy'))
    sel=np.arange(17)
    assert abs(p).sum()/3<.65
    for j in range(3):
        f,g,h,d=active_fields(x,v,p/3,sel)
        if j==0:
            F=f[:,:17]
            b=(a@g).transpose(0,2,1)
            r=u[:,:,None]+b
            delta=-(u*u).sum(1)[:,None]-2*(v[...,None]*b).sum(1)
            log=log[:,None]+2*f@a.T
        x=x+((p/scale/3)@g).reshape(x.shape)
        A=h+np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        r=inv@r
        v=(A@v[...,None])[...,0]
        log+=l[:,None]
        delta-=(inv*d).sum((1,2))[:,None]
    E=e[:,None]+1e6*((delta+(r*r).sum(1))/DEN+(energy(x)-w)[:,None])
    Y=active_fields(x,v,np.zeros(M),sel)[0][:,:17]
    return np.stack([log,E],axis=-1),F,Y
def main_chunk(row,t):
    joint,F,Y=shared(row,t)
    arr=[joint]
    for name,n,counts in [('repeat',1,[1,2]),('static',3,[3]),('free',3,[3]),('wide',3,[3])]:
        vals=paths(row,t[name],n,counts)
        arr.append(np.stack(vals,1).reshape(len(F),-1,2))
    return np.concatenate(arr,1),F,Y
def part(arg):
    s,i=arg
    z=block(data(s),slice(i,i+1200))
    return parts(z,lambda row:main_chunk(row,pars),100)
def score(seeds):
    names=['linear','match','energy','previous','twice','static','free','wide']
    with ProcessPoolExecutor(7) as pool:
        jobs=pool.map(part,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            out,F,Y=map(np.concatenate,zip(*(next(jobs) for _ in range(8))))
            assert np.isfinite(out).all()
            z=data(s)
            d={'base':np.stack([z[5],z[3]],1).reshape(24,400,2)}
            for i,k in enumerate(names):d[k]=out[:,i].reshape(24,400,2)
            if s in archive:
                np.testing.assert_allclose(d['previous'],np.load(old/f'power{s}.npz')['both'],rtol=0,atol=1.e-7)
            means={}
            for k,A in [('base',F),('linear',Y),('match',Y),('energy',Y)]:
                l=d[k][:,:,0].ravel()
                wt=np.exp(l-l.max());wt/=wt.sum()
                means[k]=wt@A
            np.savez_compressed(root/f'scores{s}.npz',**d,means=np.stack(list(means.values())))
            print(s,{k:np.round(pair(a,d['previous']),3).tolist() for k,a in d.items() if k!='previous'},flush=True)
if __name__=='__main__':
    pars=primary()
    np.savez(root/'experiment.npz',**pars)
    score(dict(all=new+archive,fresh=new,extra=confirm,archive=archive)[sys.argv[1]])
