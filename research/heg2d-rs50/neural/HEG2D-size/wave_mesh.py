# SPDX-License-Identifier: Apache-2.0
"""Periodic particle mesh for the added neutral filter only, not the map or determinant."""
import numpy as np
from scipy.fft import fft2,ifft2,next_fast_len
from scipy.special import erfc,eval_laguerre,j0
from scipy.integrate import quad
from base import box,tau50,save,positions,Path
import wave_forecast as wf, mode_bank as mb

class Mesh:
    """Input is one Nx2 point in fractional box coordinates. Returns fractional gradient."""
    def __init__(self,k,flat=False,step=.16,width=.5,cut=6.):
        n,r,up,L=box(k)
        t=tau50*(r/50)**1.5
        s=t*(1+r/20)
        self.n=n
        self.side=L/r
        self.m=m=next_fast_len(int(np.ceil(self.side/step)))
        self.h=h=self.side/m
        self.width=width
        self.offset=np.arange(-int(np.ceil(cut*width/h)),int(np.ceil(cut*width/h))+1)
        if width**2>=.5:raise ValueError('unstable deconvolution')
        q1=2*np.pi*np.fft.fftfreq(m,d=h)
        q=np.hypot(q1[:,None],q1[None,:])
        q[0,0]=1.
        x=q*q/4
        w=-2*s/(n*r*q)*erfc(2*np.sqrt(t)*q/r)*x*(1-x/3 if flat else 1)
        w[0,0]=0.
        self.C=w*np.exp(-(1-2*width**2)*x)
        self.self_term=.5*n*np.sum(w*np.exp(-x))
    def __call__(self,pos):
        n,m,h,w=self.n,self.m,self.h,self.width
        y=(pos%1)*self.side
        assert y.shape==(n,2)
        j=np.rint(y/h).astype(int)[:,:,None]+self.offset
        u=j*h-y[:,:,None]
        g=h/(w*np.sqrt(np.pi))*np.exp(-(u/w)**2)
        dg=g*(2*self.side/w**2)*u
        ix=(j[:,0,:,None]%m,j[:,1,None,:]%m)
        grid=np.zeros((m,m))
        np.add.at(grid,ix,g[:,0,:,None]*g[:,1,None,:])
        rho=fft2(grid)
        value=.5*np.sum(self.C*(rho.real**2+rho.imag**2))-self.self_term
        pot=(m*m*ifft2(self.C*rho).real)[ix]
        grad=np.stack([np.einsum('nij,ni,nj->n',pot,dg[:,0],g[:,1]),
                       np.einsum('nij,ni,nj->n',pot,g[:,0],dg[:,1])],axis=1)
        return value,grad

def radial(k,y,flat):
    n,r,_,L=box(k)
    t=tau50*(r/50)**1.5
    c=2*np.sqrt(t)/r
    C=-(1+r/20)*t/r
    def lag(angle):
        b=np.cos(angle)**2
        z=b*y*y
        return np.exp(-z)*(b*(1-z)-(2/3*b*b*eval_laguerre(2,z) if flat else 0))
    def hankel(q):
        x=q*q/4
        return erfc(c*q)*j0(y*q)*np.exp(-x)*x*(1-x/3 if flat else 1)
    a=2/np.sqrt(np.pi)*quad(lag,np.arctan(2*c),np.pi/2,epsabs=1.e-13)[0]
    b=quad(hankel,0,25,epsabs=1.e-13,limit=300)[0]
    return C*np.array([a,b])

def test(name):
    k=wf.keys[name]
    n,r,up,L=box(k)
    raw=np.load(Path(wf.folder,k+'.npz'))['rows'][:8,0]
    x=positions(raw,n)[0]
    x=np.concatenate([x,(x+.314159)%1,(.5+.08*(x-.5))])
    f,g,_=mb.changes(x,k,np.zeros(8))
    out={}
    for flat in (False,True):
        b=np.array([0,0,0,.25,-1/48 if flat else 0])
        val=f@b
        grad=g@b
        d={}
        for step in [.30,.24,.20,.16]:
            op=Mesh(k,flat,step)
            a,c=map(np.array,zip(*(op(z) for z in x)))
            err=np.max(abs(a-val))
            derr=np.max(abs(c.reshape(len(x),-1)-grad))
            d[str(step)]=dict(grid=op.m,stencil=len(op.offset),value=err,gradient=derr,
                translation=np.max(abs(a[:8]-a[8:16])),net=np.max(abs(c.sum(1))))
            print(name,flat,step,op.m,err,derr,flush=True)
        assert err<1.e-8 and derr<1.e-6
        z=np.array([radial(k,y,flat) for y in [0.,.01,.2,.5,1.,2.,4.,8.,16.]])
        d['pair_error']=np.max(abs(z[:,0]-z[:,1]))
        assert d['pair_error']<1.e-10
        out['flat' if flat else 'neutral']=d
    return out

if __name__=='__main__':save('mesh_results.json',{name:test(name) for name in wf.keys})
