# SPDX-License-Identifier: Apache-2.0
"""Generate exact response polynomials on frozen maps at half and full duration."""
import numpy as np
import time,os,sys,hashlib
from pathlib import Path
from common import fields,dims
from build import potential,tau50
from transport import energy
from equations import evaluate,unpack,reference

T=Path(os.environ['T'])
B=Path(os.environ['B'])
dot=lambda x,y:np.einsum('ni,ni->n',x,y)
mul=lambda a,x:(a@x[...,None])[...,0]
def features(x,L,rs):
    m,n,_=x.shape
    tau=tau50*(rs/50)**1.5
    k=-L**2/(2*tau)
    V,BV=potential(x,L,tau)
    g,H=fields(x,np.zeros((m,2*n)),n/26)[2:4]
    def third(v):
        return fields(x,np.ascontiguousarray(v),n/26)[4]
    v=[g]
    for _ in range(5):v.append(mul(H,v[-1]))
    # The edge field is a gradient, so its second derivative is fully symmetric.
    dh=[third(v[0]),third(v[1])]
    F=[-tau*V[:,2]]
    G=[-tau*BV[:,:,2]]
    for power in range(5):
        grad=2*v[power+1]
        for i in range((power+1)//2):
            j=power-i-1
            grad+=(1 if i==j else 2)*mul(dh[i],v[j])
        F.append(k*dot(g,v[power]))
        G.append(k*grad)
    # Bounded functions of the strain eigenvalues. Never invert I minus a real H.
    gamma=16.
    b=np.linalg.solve(np.eye(2*n)+gamma*(H@H),g[...,None])[...,0]
    h=mul(H,b)
    db=third(b)
    F.extend([k*dot(g,b),k*dot(g,h)])
    G.extend([2*k*(h-gamma*mul(db,h)),k*(2*mul(H,h)+mul(db,b)-gamma*mul(third(h),h))])
    return np.column_stack(F),np.stack(G,axis=2)

def test(x,L,rs,F,G):
    x=x[:3]
    rng=np.random.default_rng(1656)
    for _ in range(2):
        z=rng.normal(size=x.shape)
        z/=np.linalg.norm(z)
        h=2.e-6
        fd=(features(x+h*z,L,rs)[0]-features(x-h*z,L,rs)[0])/(2*h)
        np.testing.assert_allclose(fd,np.einsum('ni,nij->nj',z.reshape(len(z),-1),G[:3]),atol=3.e-7,rtol=1.e-5)
    y=(x+.315)%1.
    y[:,[0,1]]=y[:,[1,0]]
    np.testing.assert_allclose(features(y,L,rs)[0],F[:3],atol=1.e-8,rtol=0)
    g,H=fields(x,np.zeros((len(x),2*x.shape[1])),x.shape[1]/26)[2:4]
    lam,U=np.linalg.eigh(H)
    w=mul(U.transpose(0,2,1),g)**2
    scale=-L**2/(2*tau50*(rs/50)**1.5)
    for j,t in enumerate([lam**i for i in range(5)]+[1/(1+16*lam**2),lam/(1+16*lam**2)]):
        np.testing.assert_allclose(F[:3,j+1],scale*(w*t).sum(1),atol=1.e-11,rtol=0)

def chunk(n,rs,L,duration,x,u,v,e,log,check):
    x=x.copy()
    F,G=features(x,L,rs)
    if check:test(x,L,rs,F,G)
    y=x.copy()
    R=np.concatenate([u[:,:,None],G],axis=2)
    lin=np.einsum('ni,nij->nj',v,G)
    delta=-dot(u,u)
    h=duration/8
    result=[]
    for j in range(1,9):
        _,_,g,H,D=fields(y,v,n/26)
        J=np.eye(2*n)+h*H
        sign,ld=np.linalg.slogdet(J)
        assert np.all(sign==1)
        inv=np.linalg.inv(J)
        R=inv@R
        v=mul(J,v)
        delta-=h*np.einsum('nij,nij->n',inv,D)
        log=log+ld
        y+=h*g.reshape(x.shape)
        if j in (4,8):
            r,U=R[:,:,0],R[:,:,1:]
            scale=1.e6/(2*n*L**2)
            e0=e+scale*(delta+dot(r,r))+1.e6*(energy(y,L)-energy(x,L))
            t=h*j
            linear=2*scale*t*(np.einsum('ni,nij->nj',r,U)-lin)
            K=scale*t*t*(U.transpose(0,2,1)@U)
            result.append(np.column_stack([log,e0,t*F,linear,K[:,*np.triu_indices(F.shape[1])]]))
    return np.stack(result,axis=1)

def process(label):
    legacy=label.isdigit()
    new=label.endswith(('_30','_20','_10'))
    if legacy:
        n,rs,duration=26,50,1.6
        L=rs*np.sqrt(n*np.pi)
        a=np.load(B/f'phys{label}.npz')
        ids=np.arange(9600).reshape(24,400)[:,::10].ravel()
        data=[a[k][ids].copy() for k in ('x','u','v','e','log')]
        ref=np.load(B/f'arms{label}.npz')['wide8'][:,::10]
        shape=(24,40)
        seed,sha=int(label),'see HEG2D-balance'
    else:
        s=label.removeprefix('fresh')
        n,rs,L=dims(s)
        duration=1.
        raw=np.load((Path('draws') if new else T/'data')/f'{label}.npz')
        rows=raw['rows'] if new else raw['rows'][:,2::8]
        shape=rows.shape[:2]
        seed,sha=int(raw['seed']),str(raw['sha'])
        if new:assert sha==hashlib.sha256(Path('models',label,'params.npz').read_bytes()).hexdigest()
        r=rows.reshape(-1,4*n+2)
        x=r[:,2:2+n*2].copy().reshape(-1,n,2)
        u=r[:,2+n*2:].copy()
        data=[x,u,u,r[:,0].copy(),np.zeros(len(x))]
        if not new:
            a=np.load(Path(os.environ['S'])/'series'/f'{label}.npz')['z']
            ref=np.stack([a[:,:,0]+2*(a[:,:,2]+a[:,:,3]),
                          a[:,:,1]+a[:,:,15]+a[:,:,16]+a[:,:,28]+2*a[:,:,29]+a[:,:,41]],axis=-1)
    z=np.vstack([chunk(n,rs,L,duration,*(x[i:i+32] for x in data),i==0)
                 for i in range(0,len(data[0]),32)]).reshape(*shape,2,54)
    assert np.isfinite(z).all()
    err=None
    if not new:
        val=evaluate(unpack(z[:,:,1]),reference)
        err=np.abs(val-ref).max(axis=(0,1))
        np.testing.assert_allclose(val,ref,atol=1e-6,rtol=0)
    base=np.stack([data[4],data[3]],axis=-1).reshape(*shape,2)
    extra=dict(rates=raw['rates'],point=rows[:4,0,:]) if new else dict(error=err)
    np.savez_compressed(f'archive/{label}.npz',z=z,base=base,seed=seed,sha=sha,**extra)
    print(label,err,round(time.process_time(),2),flush=True)
if __name__=='__main__':
    Path('archive').mkdir(exist_ok=True)
    for label in sys.argv[1:]:process(label)
