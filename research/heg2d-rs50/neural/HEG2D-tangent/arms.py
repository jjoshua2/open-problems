# SPDX-License-Identifier: Apache-2.0
"""Matched cusp ablations under identical transported nodes. Two outer amplitudes."""
from base import *
from scipy.special import erfc
import sys

variants=['none','quarter','fifth','three_tenths','root','monotone','parallel','opposite','scaled','rational']
families=['spectral','reciprocal']
# width in bohr for h(x)=gamma R exp(-R²/w²), keeping tangent exactly gamma at contact.
def cusps(x,k):
    n,r,up,L=box(k)
    R,radial=pair(x,L,up)
    i,j=np.triu_indices(n,1)
    same=(i<up)==(j<up)
    def fn(w,mask=1):
        t=(R/w)**2
        h=np.exp(-t)*mask
        return radial(R*h,(1-2*t)*h)
    w=r/4
    def mono():
        return radial(-w*np.sqrt(np.pi)/2*erfc(R/w),np.exp(-(R/w)**2))
    # A change of sign in d(R e^-t)/dR is unnecessary for the cusp.
    # Test a second monotone-distance family with a rational core and a Gaussian tail.
    def rational():
        t=R/w
        h=np.exp(-t*t)/(1+t)
        return radial(R*h,h*(1/(1+t)-2*t*t))
    a=[(np.zeros(len(x)),np.zeros((len(x),2*n))),fn(w),fn(.2*r),fn(.3*r),fn(np.sqrt(r)),mono(),
       fn(w,same),fn(w,~same),fn(w*np.sqrt(15/r)**.5),rational()]
    return np.column_stack([y for y,g in a]),np.stack([g for y,g in a],axis=2)


def batch(k,raw,check=False,extra=None):
    n,r,up,L=box(k)
    s=1e6/(2*n*L**2)
    x,u=positions(raw,n)
    f,g=features(x,L,r)
    coeff=np.column_stack([spectral,reciprocal(r)])
    fa,ga=f[:,ids]@coeff,g[:,:,ids]@coeff
    F,G=cusps(x,k)
    if check:
        dx=np.random.default_rng(154).normal(size=x.shape)/n
        h=1e-5
        fd=(cusps(x+h*dx,k)[0]-cusps(x-h*dx,k)[0])/(2*h)
        np.testing.assert_allclose(fd,np.einsum('ni,nij->nj',dx.reshape(len(x),-1),G),atol=5e-7)
    # Additional log terms on the INPUT state if testing held parameters by reweighting.
    if extra is None:
        a=np.zeros(len(x))
        b=np.zeros_like(u)
    else:
        a,b=extra
    W=np.concatenate([(u+b)[:,:,None],ga,G],axis=-1)
    R=W.copy()
    y=x.copy()
    v=u.copy()
    ld=np.zeros(len(x))
    div=np.zeros(len(x))
    for j in range(1,9):
        D,H,T=fields(y,v,n/26)[2:5]
        J=np.eye(2*n)+H/8
        sg,l=np.linalg.slogdet(J)
        assert (sg==1).all()
        ld+=l
        inv=np.linalg.inv(J)
        R=inv@R
        div-=np.einsum('nij,nij->n',inv,T)/8
        y+=D.reshape(y.shape)/8
        v=mul(J,v)
    A,B=cusps(y,k)
    out=R[:,:,0,None,None]+R[:,:,1:3,None]+(B-R[:,:,3:])[:,:,None,:]
    intercept=raw[:,0]+1e6*(energy(y,L)-energy(x,L))+s*(div-dot(u,u)-2*dot(u,b))
    linear=np.einsum('ni,nij->nj',u,ga)[:,:,None]+(
        np.einsum('ni,nij->nj',v,B)-np.einsum('ni,nij->nj',u,G))[:,None,:]
    E=intercept[:,None,None]+s*(np.sum(out*out,axis=1)-2*linear)
    log=ld[:,None,None]+2*(fa[:,:,None]+(A-F+a[:,None])[:,None,:])
    z=np.stack([log,E],axis=-1)
    if check:
        np.testing.assert_allclose(z[:,:,6,0]+z[:,:,7,0]-z[:,:,0,0],z[:,:,1,0],atol=1e-9)
    return z


def generate(k,folder='draws'):
    start=time.process_time()
    raw=raw_data(k,folder)['rows']
    X=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([batch(k,X[i:i+32],i==0) for i in range(0,len(X),32)]).reshape(*raw.shape[:2],2,len(variants),2)
    assert np.isfinite(z).all()
    if k in development:
        saved=np.load(old/folder/(k+'_arms.npz'))['y']
        np.testing.assert_allclose(z[:,:,0,0],saved[3],atol=1e-7,rtol=0)
        if k==targets[0]:np.testing.assert_allclose(z[:,:,1,0],saved[8],atol=1e-7,rtol=0)
    np.savez_compressed('cache/'+k+'_'+folder+'_cusp.npz',z=z)
    print('CPU',time.process_time()-start,flush=True)
    return z


def report(k,z):
    d={}
    for j,name in enumerate(families):
        base=z[:,:,j,0]
        d[name]={t:change(z[:,:,j,h],base,h==1) for h,t in enumerate(variants)}
        print(k,name,[round(a['gain'][0],3) for a in d[name].values()],d[name]['quarter']['gain'][1],flush=True)
    return d


if __name__=='__main__':
    result={}
    for k in development:
        result[k]=report(k,generate(k))
        save('cusp.json',result)
