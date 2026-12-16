# SPDX-License-Identifier: Apache-2.0
"""Matrix-free six-Gaussian flow and inverse-transpose propagation of gradients."""
import numpy as np
from scipy.fft import fft,fft2,ifft2,next_fast_len
from scipy.sparse.linalg import cg,LinearOperator
from common import par,fields
from base import box,save,positions,Path
import wave_forecast as wf

class Flow:
    def __init__(self,n,step=.12,width=.32,cut=6.):
        self.n=n
        self.R=np.sqrt(n*np.pi)
        self.m=m=next_fast_len(int(np.ceil(self.R/step)))
        self.h=self.R/m
        self.width=width
        side=int(np.ceil(cut*width/self.h))
        self.off=np.arange(-side,side+1)
        q=2*np.pi*np.fft.fftfreq(m,d=self.h)
        q2=q[:,None]**2+q[None,:]**2
        a=4*np.pi*np.array([.65,1.,1.6,2.5,4.,6.5])/26
        assert (1/(4*a)-width**2/2>0).all()
        self.C=sum(s*np.pi/(312*z*z)*np.exp(-q2*(1/(4*z)-width**2/2))
                   for s,z in zip(par,a))/(n*self.R**2)
        self.zero=self.C[0,0]
        self.C[0,0]=0.
        # Separable Fourier multipliers allow exact trace self terms in fixed stencil work.
        idx=(self.off[:,None]-self.off[None,:])%m
        self.auto=[(s*np.pi/(312*z*z)/(n*self.R**2),
                    fft(np.exp(-q**2*(1/(4*z)-width**2/2))).real[idx])
                   for s,z in zip(par,a)]
    def evaluate(self,x,trace=False,blocks=False):
        """Return fractional D and a callable computing its Jacobian times a vector."""
        n,m,h,w,R=self.n,self.m,self.h,self.width,self.R
        y=(x.reshape(n,2)-np.floor(x.reshape(n,2).real))*R
        j=np.rint(y.real/h).astype(int)[:,:,None]+self.off
        u=j*h-y[:,:,None]
        g=h/(w*np.sqrt(np.pi))*np.exp(-(u/w)**2)
        p=(2*R/w**2)*u
        b=g*p
        c=g*(p*p-2*R**2/w**2)
        ix=(j[:,0,:,None]%m,j[:,1,None,:]%m)
        def pair(a,b):return a[:,:,None]*b[:,None,:]
        def spread(arr):
            z=np.zeros((m,m),dtype=arr.dtype)
            np.add.at(z,ix,arr)
            def real(t):return (m*m*ifft2(self.C*fft2(t)).real)[ix]
            return real(z.real)+1j*real(z.imag) if np.iscomplexobj(z) else real(z)
        def gather(z,a,b):return np.einsum('nij,ni,nj->n',z,a,b)
        def grad(z):return np.stack([gather(z,b[:,0],g[:,1]),gather(z,g[:,0],b[:,1])],axis=1)
        U=spread(pair(g[:,0],g[:,1]))
        D=grad(U)
        xx=gather(U,c[:,0],g[:,1])
        xy=gather(U,b[:,0],b[:,1])
        yy=gather(U,g[:,0],c[:,1])
        def product(v):
            vx,vy=v.reshape(n,2).T
            a=pair(b[:,0]*vx[:,None],g[:,1])+pair(g[:,0],b[:,1]*vy[:,None])
            fixed=np.stack([xx*vx+xy*vy,xy*vx+yy*vy],axis=1)
            return (grad(spread(a))+fixed).reshape(v.shape)
        if not (trace or blocks):return D,product
        block=np.stack([xx,xy,xy,yy],axis=1).reshape(n,2,2)
        for coef,K in self.auto:
            def bil(v,z):return np.sum((v@K)*z,axis=1)
            L,R0=b[:,0],b[:,1]
            X,Y=g[:,0],g[:,1]
            block[:,0,0]+=coef*bil(L,L)*bil(Y,Y)
            block[:,1,1]+=coef*bil(X,X)*bil(R0,R0)
            cross=coef*bil(L,X)*bil(Y,R0)
            block[:,0,1]+=cross
            block[:,1,0]+=cross
        v=b.sum(2)*g[:,::-1].sum(2)
        block-=self.zero*v[:,:,None]*v[:,None,:]
        return D,product,block if blocks else np.trace(block,axis1=1,axis2=2).sum()
    def recover(self,y):
        """Return the inverse and number of fixed-point evaluations at each step."""
        assert wf.breadth.bound(self.n)<1
        counts=[]
        for step in range(8):
            x=y
            for i in range(160):
                z=y-self.evaluate(x)[0]/8
                if abs(z-x).max()<5.e-14:break
                x=z
            else:raise ArithmeticError('inverse failed')
            counts.append(i+1)
            y=z
        return y,counts
    def push(self,x,g):
        """Apply the map and J^(-T)g. No determinant or log-Jacobian evaluation."""
        assert wf.breadth.bound(self.n)<1
        counts=[]
        for step in range(8):
            D,H=self.evaluate(x)
            def mat(v):return v+H(v)/8
            J=LinearOperator((2*self.n,)*2,matvec=mat,dtype=float)
            used=[]
            g,info=cg(J,g.ravel(),rtol=1.e-12,atol=0.,maxiter=160,callback=lambda a:used.append(1))
            if info!=0:raise ArithmeticError('gradient solve failed')
            counts.append(len(used))
            x=x+D/8
        return x,g,counts

def check(name):
    k=wf.keys[name]
    n,r,up,L=box(k)
    x=positions(np.load(Path(wf.folder,k+'.npz'))['rows'][:2,0],n)[0]
    x=np.concatenate([x,.5+.08*(x[:1]-.5)])
    v=np.random.default_rng(115).normal(size=(len(x),2*n))
    g=v.copy()
    y=x.copy()
    for i in range(8):
        d,H=fields(y,v,n/26)[2:4]
        if not i:D0,H0=d,H
        g=np.linalg.solve(np.eye(2*n)+H/8,g[...,None])[...,0]
        y+=d.reshape(x.shape)/8
    op=Flow(n)
    out=[]
    for j,z in enumerate(x):
        d,h=op.evaluate(z)
        b,u,counts=op.push(z,v[j])
        recovered,steps=op.recover(y[j])
        e=dict(field=abs(d.ravel()-D0[j]).max(),product=abs(h(v[j])-H0[j]@v[j]).max(),
              translation=abs(h(np.ones(2*n))).max(),pushed=abs(b-y[j]).max(),
              gradient=abs(u-g[j]).max(),inverse=abs(recovered-z).max())
        print(name,j,np.array(list(e.values())),max(counts),max(steps),flush=True)
        assert max(e.values())<1.e-7
        out.append(dict(errors=e,cg=counts,inverse_iterations=steps))
    return dict(probes=out,grid=op.m,stencil=len(op.off))
if __name__=='__main__':save('flow_results.json',{name:check(name) for name in wf.keys})
