# SPDX-License-Identifier: Apache-2.0
"""Two-sided HEG comparison including uncertainty in the balance normalization."""
import argparse
import time
import resource
import numpy as np
from scipy.special import expit
from base21 import bank,sha,read,compact,Path,OUT,C,K,N,RS,Parent,eq,q
from uncertainty import _autocov,_blocks

CENTER=-32062.
BLOCKS=(8,32,128,512,1024)
NAMES=('a','b','gain','overlap','signMass','netKinetic','netPotential')


def sample_rows(subject,key,comparison):
    x,y,d=bank(key)
    cfg=d['cfg']
    assert (cfg['phase'],cfg['ids'],cfg['n'],cfg['rs'])==(subject.key,subject.ids,N,RS)
    mat=x.reshape(-1,N,2)
    cross=[]
    for i in range(0,len(mat),512):
        z,e,T=comparison.evaluate(mat[i:i+512])
        cross.append(np.c_[z[:,:2],q(z),e,T])
    own=y[:,:,[5,6,4,1,2]].copy()
    own[:,:,2]*=N
    v=np.vstack(cross).reshape(own.shape)
    assert np.isfinite(v).all()
    return own,v,d


def rows(left,right,g,offset):
    # alpha, beta are the log guide factors. The densities A and B here
    # include their guide, but the quantities to integrate are physical.
    l,s,p,e,t=left.transpose(2,0,1)
    r,h,q2,f,v=right.transpose(2,0,1)
    alpha,beta=np.log1p(g[0]*p/C),np.log1p(g[1]*q2/C)
    lr=2*(r-l-offset)+beta-alpha
    u,w=expit(-lr),expit(lr)
    a,b=u*np.exp(-alpha),w*np.exp(-beta)
    overlap=np.sqrt(a*b)
    return np.stack([u,w,a,b,a*(e-CENTER),b*(f-CENTER),s*h*overlap,
                     (s*h<0)*overlap,a*t,b*v],axis=2)


def estimate(A,B):
    # Relative guide normalization is a ratio of cross-masses.
    z=A[...,1]/B[...,0]
    m=A+z[...,None]*B
    x,y=m[...,2],m[...,3]
    a,b=m[...,4]/x,m[...,5]/y
    kin=m[...,8]/x-m[...,9]/y
    assert np.all(x.real>0) and np.all(y.real>0) and np.all(z.real>0)
    return np.stack([a+CENTER,b+CENTER,a-b,m[...,6]/np.sqrt(x*y),
                     m[...,7]/np.sqrt(x*y),kin,a-b-kin],axis=-1)


def jack(U,V,est=estimate):
    a,b=U.mean((0,1)),V.mean((0,1))
    one=lambda u:(u.sum(0)-u)/(len(u)-1)
    ra=est(one(U.mean(1)),b)
    rb=est(a,one(V.mean(1)))
    return est(a,b),ra,rb


def errors(ra,rb):
    return np.sqrt(sum((len(x)-1)*x.var(0) for x in (ra,rb)))


def describe(U,V,est=estimate,names=NAMES):
    z,ra,rb=jack(U,V,est)
    chain=errors(ra,rb)
    splits=[]
    for i in (0,1):
        def subset(x,k):
            return x[k::2] if i==0 else np.split(x,2,axis=1)[k]
        a,b=[jack(subset(U,k),subset(V,k),est) for k in (0,1)]
        err=(np.hypot(errors(*a[1:]),errors(*b[1:])) if i==0 else
             errors(a[1]-b[1],a[2]-b[2]))
        splits.append(np.stack([a[0]-b[0],err],1))
    A,B=U.mean((0,1)),V.mean((0,1))
    # Differentiate the complete smooth reduction, including z. Complex-step
    # uses a 64-bit real part and a 64-bit directional derivative.
    parts=[]
    blocks={}; lag=[]
    for i,M in enumerate((U,V)):
        J=[]
        for d in np.eye(len(A)):
            h=1.e-16
            v=est(A+1j*h*d*(i==0),B+1j*h*d*(i==1))
            J.append(v.imag/h)
        J=np.stack(J)
        influence=(M-M.mean((0,1)))@J
        m,t=M.shape[:2]
        _,ac=_autocov(influence)
        lag.append(np.array(ac['lagSE'])**2)
        for b in BLOCKS:
            if 2*b<=t:
                blocks[b]=blocks.get(b,0)+_blocks(influence,b)/(m*t)
        parts.append(dict(ac=ac,influenceVariance=influence.var((0,1)),
                          absolute=np.quantile(abs(influence),[.99,.999,1],axis=(0,1))))
    out={}
    for i,k in enumerate(names):
        errs={b:np.sqrt(v[i]) for b,v in blocks.items() if 2*b<=min(U.shape[1],V.shape[1])}
        out[k]=dict(value=[z[i],chain[i]],blocks=errs,maxBlockSE=max(errs.values()),
                    lagSE=np.sqrt(sum(lag)[i]),start=splits[0][i],time=splits[1][i])
    norm=A[1]/B[0]
    ws=np.concatenate([U[:,:,2:4].reshape(-1,2)/np.prod(U.shape[:2]),
                       norm*V[:,:,2:4].reshape(-1,2)/np.prod(V.shape[:2])])
    w=ws/ws.mean(0)
    return dict(stats=out,signals=parts,means=[A,B],ratio=norm,
                ESS=1/(w*w).mean(0),maxRelative=w.max(0),cross=[A[1],B[0]],
                chainSums=[U.sum(1),V.sum(1)])


def compare(a,b,key1,key2,name):
    start=time.monotonic()
    p,r=Parent(a),Parent(b)
    u,v,d=sample_rows(p,key1,r)
    y,x,f=sample_rows(r,key2,p)
    assert not set(d['motion']['chainIDs']).intersection(f['motion']['chainIDs'])
    assert d['cfg']['seed']!=f['cfg']['seed']
    # Fix an overall amplitude shift with a separate pilot draw.
    seed=bank('pilot0')[0][:,1]
    offset=np.median(r.log(seed)[:,0]-p.log(seed)[:,0])
    g=[int(c['cfg']['guide']) for c in (d,f)]
    U,V=[rows(l,h,g,offset) for l,h in [(u,v),(x,y)]]
    result=describe(U,V)
    # Numeric reversal and identical-state tests of the ratio and error code.
    back=describe(rows(y,x,g[::-1],-offset),rows(v,u,g[::-1],-offset))
    eq(back['stats']['gain']['value'],np.array(result['stats']['gain']['value'])*[-1,1],1.e-9)
    eq(back['stats']['overlap']['value'],result['stats']['overlap']['value'],1.e-9)
    same=rows(u,u,[g[0]]*2,0.)
    check=estimate(same.mean((0,1)),same.mean((0,1)))
    eq(check[:4],[d['stats']['E']['value'][0]]*2+[0.,1.])
    result.update(sources=[key1,key2],banks=[d['bank'],f['bank']],ids=[p.ids,r.ids],
                  offset=offset,guide=g,code=sha(Path(__file__)),seconds=time.monotonic()-start,
                  peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUT/(name+'.json'),result)
    print(name,result['stats']['gain']['value'],result['stats']['gain']['maxBlockSE'],
          result['stats']['overlap']['value'],result['ESS'],flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('a'); ap.add_argument('b')
    ap.add_argument('key1'); ap.add_argument('key2'); ap.add_argument('name')
    args=ap.parse_args()
    compare(args.a,args.b,args.key1,args.key2,args.name)
