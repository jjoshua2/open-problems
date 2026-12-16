# SPDX-License-Identifier: Apache-2.0
"""Analytic energy for arbitrary multiplier of the per-electron capped term."""
from sample26 import np,nb,nn,b,N,L,params,njit,prange,src,hashlib,time

@njit(cache=True)
def field(x,c,w):
    F=np.zeros((N,2))
    J=np.zeros((N,2,52))
    lap=np.zeros((N,2))
    for i in range(N):
        for j in range(i):
            dx=x[i,0]-x[j,0]
            dy=x[i,1]-x[j,1]
            d=np.array([dx-np.rint(dx),dy-np.rint(dy)])
            r=np.sqrt(d[0]**2+d[1]**2)
            if r>=.5:continue
            e,ep,epp=nb.poly_d(c[int((i<13)!=(j<13))],2*r)
            for a in range(2):
                F[i,a]+=e*d[a]
                F[j,a]-=e*d[a]
                q=2*(epp+3*ep/r)*d[a]
                lap[i,a]+=q
                lap[j,a]-=q
                for z in range(2):
                    v=(e if a==z else 0.)+ep*d[a]*d[z]/r
                    J[i,a,2*i+z]+=v
                    J[j,a,2*j+z]+=v
                    J[i,a,2*j+z]-=v
                    J[j,a,2*i+z]-=v
    val=.5*w*np.sum(F**2,axis=1)
    grad=np.zeros((N,52))
    tr=np.zeros(N)
    for i in range(N):
        for a in range(2):
            tr[i]+=w*(np.dot(J[i,a],J[i,a])+F[i,a]*lap[i,a])
            grad[i]+=w*F[i,a]*J[i,a]
    return val,grad,tr

@njit(cache=True)
def capped(f,limit):
    v,g,l=f
    t=np.maximum(v-limit,0.)
    z=1+(t/limit)**2
    value=np.sum(v-t+t/np.sqrt(z))
    slope=z**(-1.5)
    curvature=-3*t/limit**2*z**(-2.5)
    return value,slope@g,np.dot(slope,l)+np.dot(curvature,np.sum(g*g,axis=1))

@njit(cache=True)
def evaluate(x,par,limits):
    u,c,p,w,bb,a,bc,coeff=par
    kin,_,g,_=nb.kinetic_with_grad(x,u,c,p,bc)
    h,lap,_=nn.corr_derivs(x,w,bb,a)
    scale=1.e6/(2*N*L**2)
    e0=1.e6*(kin+b.potential(x)/(L*N))-scale*(lap+2*np.dot(g,h)+np.dot(h,h))
    f=field(x,c,coeff)
    out=np.empty((len(limits),3))
    for i,B in enumerate(limits):
        A,G,T=capped(f,B)
        out[i,0]=A
        out[i,1]=-scale*(T+2*np.dot(g+h,G))
        out[i,2]=-scale*np.dot(G,G)
    return e0,out

@njit(cache=True,parallel=True)
def batch(y,par,limits):
    e=np.empty((len(y),y.shape[1]))
    features=np.empty((len(y),y.shape[1],len(limits),3))
    for i in prange(len(y)):
        for j in range(y.shape[1]):
            x=y[i,j,:52].copy().reshape(26,2)
            e[i,j],features[i,j]=evaluate(x,par,limits)
    return e,features

if __name__=='__main__':
    start=time.process_time()
    limits=np.array([4.,2.,1.,.5,.25])
    for key in ['cap','zero']:
        r=np.load('draws/repair_'+key+'.npz')
        y=r['y']
        e,f=batch(y,params(),limits)
        x=y[:,:,:52].reshape(*e.shape,N,2)
        m=(abs(np.exp(2j*np.pi*x).mean(2))**2).mean(2)
        spin=np.r_[np.ones(13),-np.ones(13)]
        sm=(abs((np.exp(2j*np.pi*x)*spin[None,None,:,None]).mean(2))**2).mean(2)
        assert np.isfinite(f).all() and np.isfinite(e).all()
        np.savez_compressed(key+'.npz',limits=limits,e=e,f=f,mode=m,spin=sm,
                            probes=y[:,::60],peak=y[:,:,54],rates=r['rates'],seed=r['seed'],
                            gain=r['gain'],sha=hashlib.sha256(src.read_bytes()).hexdigest())
        direct=e+r['gain']*f[:,:,0,1:].sum(-1)
        print(key,direct.mean(),direct.mean(1).std()/np.sqrt(len(y)-1),time.process_time()-start,flush=True)
