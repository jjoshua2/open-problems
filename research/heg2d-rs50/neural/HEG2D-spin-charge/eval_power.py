# SPDX-License-Identifier: Apache-2.0
"""Compare the finite charge-power map and nested controls at the same points."""
from fit_power import *
from replay_triads import pair
def transport(x,u,v,w,pars,steps):
    F,G=fields(x,v,select(idx),True)
    b=G@pars[:,:17].T
    p=pars[0,17:]
    assert np.all(pars[:,17:]==p) and abs(p).sum()/steps<.48
    r=u[:,:,None]+b
    log=2*F@pars[:,:17].T
    delta=-(u*u).sum(1)[:,None]-2*(v[:, :,None]*b).sum(1)
    if np.any(p):
        for _ in range(steps):
            g,h,d=orbits(x,v,p/steps)
            A=h[:,0]+np.eye(52)
            sign,l=np.linalg.slogdet(A)
            assert (sign==1).all()
            inv=np.linalg.inv(A)
            r=inv@r
            v=(A@v[...,None])[...,0]
            log+=l[:,None]
            delta-=(inv*d[:,0]).sum((1,2))[:,None]
            x=x+g.reshape(x.shape)
        vc=potential(x)-w
    else:vc=np.zeros(len(x))
    return np.stack([log,1e6*((delta+(r*r).sum(1))/DEN+vc[:,None])],axis=-1)
def steps(p):
    return max(1,int(abs(p[17:]).sum()/.47)+1)
def models():
    m=dict(np.load(root/'power.npz'))
    m['bare']=np.r_[np.zeros(17),m['both'][17:]]
    m['fixed']=np.r_[m['both'][:17],np.zeros(17)]
    return m
groups=[['k3'],['power'],['both','bare'],['poweramp','fixed'],['k3both']]
def piece(args):
    s,i=args
    with np.load(root/f'base{s}.npz') as z:
        a=[z[k][i:i+1200] for k in ('x','u','v','w')]
    m=models()
    def chunk(sl):
        values=[]
        for group in groups:
            values.append(transport(*(r[sl] for r in a),np.stack([m[tag] for tag in group]),steps(m[group[0]])))
        return np.concatenate(values,axis=1)
    return np.concatenate([chunk(slice(j,j+80)) for j in range(0,1200,80)])
def run(seeds,prefix='power'):
    names=sum(groups,[])
    with ProcessPoolExecutor(7) as pool:
        jobs=pool.map(piece,[(s,i) for s in seeds for i in range(0,9600,1200)])
        for s in seeds:
            z=np.load(root/f'base{s}.npz')
            base=np.column_stack([z['log'],z['e']]).reshape(24,400,2)
            d={'base':base}
            vals=np.concatenate([next(jobs) for _ in range(8)])
            assert np.isfinite(vals).all()
            for j,name in enumerate(names):
                d[name]=base+vals[:,j].reshape(24,400,2)
            np.savez_compressed(root/f'{prefix}{s}.npz',**d)
            print(s,{k:np.round(pair(a,base),4).tolist() for k,a in d.items()},flush=True)
if __name__=='__main__':
    import sys
    run(dict(archive=earlier,test=test,hold=hold,all=test+earlier+hold)[sys.argv[1]])
