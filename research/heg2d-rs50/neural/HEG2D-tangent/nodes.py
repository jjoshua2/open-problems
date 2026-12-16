# SPDX-License-Identifier: Apache-2.0
"""Estimate the remaining backflow tangent on interpolated 15 trials by central differences."""
import os,sys
from base import *
from tangent import report
k=sys.argv[1]
assert k in targets[-2:]
os.environ['HEG_INSTANCE']=str(old/'instances'/(k+'.json'))
from nj import kinetic_with_grad,logpsi,from_patunz

def response(raw):
    n,r,up,L=box(k)
    scale=1e6/(2*n*L**2)
    x,u=positions(raw,n)
    p,c,t=from_patunz(params(k))
    def backflow(rs):
        z=params(k[:-2]+str(rs))
        return from_patunz(z)[1]*(rs/r)**np.arange(3,11)
    np.testing.assert_allclose(c,.5*(backflow(10)+backflow(20)),atol=1e-8)
    dc=1.5*(backflow(20)-backflow(10))
    h=1e-4
    # d log amplitude, d energy and d gradient, isolated determinant coordinates.
    def direction(z):
        minus=kinetic_with_grad(z,p,c-h*dc,t)
        plus=kinetic_with_grad(z,p,c+h*dc,t)
        logs=[logpsi(z,p,c+dh*dc,t) for dh in [-h,h]]
        assert logs[0][0]==logs[1][0]
        return np.r_[logs[1][1]-logs[0][1],1e6*(plus[0]-minus[0]),plus[1]-minus[1]]/(2*h)
    q=np.array([direction(z) for z in x])
    du=q[:,2:].copy()
    y=x.copy()
    v=du.copy()
    q0=features(x,L,r)[1][:,:,ids]@spectral
    R=np.stack([u,du,q0],axis=2)
    div=np.zeros(len(x))
    out=[]
    for j in range(8):
        D,H,T=fields(y,v,n/26)[2:5]
        J=np.eye(2*n)+H/8
        inv=np.linalg.inv(J)
        div-=np.einsum('nij,nij->n',inv,T)/8
        v=mul(J,v)
        R=inv@R
        y+=D.reshape(y.shape)/8
        if j in (3,7):
            d0=q[:,1]+scale*(2*(dot(R[:,:,0],R[:,:,1])-dot(u,du))+div)
            d1=2*scale*(dot(R[:,:,2],R[:,:,1])-dot(du,q0))
            for b in [.5,1.]:out.append(np.column_stack([2*q[:,0],d0+b*d1]))
    return np.stack(out,axis=1)[:,[0,2,1,3]]


def measure(z,t):
    def est(sl):
        a=z[sl]
        b=t[sl]
        den=0
        vals=np.zeros(3)
        for j,sign in enumerate([-1,1,1,-1]):
            w=weights(a[:,:,j,0])
            e=a[:,:,j,1]
            avg=(w*e).sum()
            den+=sign*avg
            dl,de=np.split(a[:,:,j,2:],2,axis=-1)
            d=np.einsum('ij,ijk->k',w,de+(e-avg)[:,:,None]*dl)
            db=(w*(b[:,:,j,1]+(e-avg)*b[:,:,j,0])).sum()
            vals-=sign*np.array([db,d[:2].sum()+d[-1],d[:2].sum()+d[-1]+db])
        return vals/den
    value=est(slice(None))
    jack=np.stack([est(np.arange(len(z))!=i) for i in range(len(z))])
    err=jack.std(axis=0,ddof=1)*(len(z)-1)/np.sqrt(len(z))
    return dict(zip(['backflow','amplitude_path','total'],np.column_stack([value,err])))


if __name__=='__main__':
    start=time.process_time()
    a=raw_data(k)['rows']
    f=a.reshape(-1,a.shape[-1])
    t=np.vstack([response(f[i:i+32]) for i in range(0,len(f),32)]).reshape(*a.shape[:2],4,2)
    z=np.load('cache/'+k+'_slope.npz')['z']
    d=measure(z,t)
    print(k,d,time.process_time()-start)
    save('nodes'+str(dims(k)[0])+'.json',d)
    np.savez_compressed('cache/'+k+'_nodes.npz',t=t)
