# SPDX-License-Identifier: Apache-2.0
"""Independent local-energy estimator for the non-neural checkpoints."""
from common import *
import os,sys
s=sys.argv[1]
os.environ['HEG_INSTANCE']='instances/HEG2D_square_'+s+'.json'
from numba import njit,prange
from heg2d_sjb import N,L,RS,SPIN,pairs,G,SH,NS_,OFF,NK,KS,poly_d,potential
from transport import energy
state=np.load('states/square_'+s+'/final_state.npz')
assert 'w' not in state
u0,c0,p0=(state[k] for k in ['uc','ec','p'])
src=Path('nj.py').read_text()
src=src[src.index('def kinetic_with_grad'):src.index('    return -0.5 * (lap')]
# Expand the existing log determinant Hessian by the full radial, spin and plane-wave terms.
exec('@njit\n'+src+'    return gx,lap,J.T@H@J+w3*(JF.T@JF),gy+w3*F\n')
@njit
def full(x,u,c,p):
    gx,lap,K,z=kinetic_with_grad(x,u,c,p)
    phase=x@G.T
    co=np.cos(phase)
    si=np.sin(phase)
    for i in range(N):
        for j in range(i):
            d=x[i]-x[j]
            d-=np.rint(d)
            r=np.sqrt(np.dot(d,d))
            spin=pairs(i,j)
            _,up,upp=poly_d(u[spin],2*r)
            _,ep,epp=poly_d(c[spin],2*r)
            v=z[2*i:2*i+2]-z[2*j:2*j+2]
            dotv=np.dot(d,v)
            A=up/r+dotv*ep/r
            B=(upp-up/r+dotv*(epp-ep/r))/(r*r)
            for a in range(2):
                for b in range(2):
                    h=A*(a==b)+B*d[a]*d[b]+ep/r*(v[a]*d[b]+v[b]*d[a])
                    for k in range(len(G)):
                        aa=p[SH[k]]+SPIN[i]*SPIN[j]*p[8+SH[k]]
                        h-=2*aa*G[k,a]*G[k,b]*(co[i,k]*co[j,k]+si[i,k]*si[j,k])
                    K[2*i+a,2*i+b]+=h
                    K[2*j+a,2*j+b]+=h
                    K[2*i+a,2*j+b]-=h
                    K[2*j+a,2*i+b]-=h
    return gx,lap,K
@njit(parallel=True)
def initial(x,u,c,p):
    k=np.empty((len(x),2*N,2*N))
    g=np.empty((len(x),2*N))
    tr=np.empty(len(x))
    for i in prange(len(x)):
        g[i],tr[i],k[i]=full(x[i],u,c,p)
    return g,tr,k
def advance(x,u,K):
    a=N/26
    amp=np.sqrt(RS/50)
    beta=np.array([.65,1.,1.6,2.5,4.,6.5])
    pc=pair*(192*np.pi**2)*beta*a
    for j in range(8):
        f,b,g,H,_=fields(x,u,a)
        if j==0:
            P=fields(x,u,a,pc)[3]
            F,B=features(f,b,g,H,a,amp)
            u=u+B@seedpar
            K=K+amp*(P+2*square*a*(H@H+fields(x,g,a)[4]))
            log=2*F@seedpar
        A=np.eye(2*N)+H/8
        log+=np.linalg.slogdet(A)[1]
        inv=np.linalg.inv(A)
        u=(inv@u[...,None])[...,0]
        D=fields(x,u,a)[4]
        K=inv@(K-D/8)@inv
        x=x+g.reshape(x.shape)/8
    return x,u,K,log
def propagate(row):
    x=row[:,2:2+2*N].reshape(-1,N,2).copy()
    v=row[:,2+2*N:].copy()
    t,K=row[:,0],row[:,1]
    g,h,H=initial(x,u0,c0,p0)
    np.testing.assert_allclose(g,v,atol=1.e-8,rtol=0)
    np.testing.assert_allclose(h,H.trace(axis1=1,axis2=2),atol=2.e-6,rtol=1.e-10)
    y,u,M,log=advance(x,g,H)
    ek=-(M.trace(axis1=1,axis2=2)+np.sum(u*u,axis=1))/(2*N*L**2)
    V=energy(y,L)-energy(x,L)+K
    assert abs(V[0]-potential(y[0])/(N*L))<1.e-12
    return np.column_stack([log,(ek+V)*1.e6])
if __name__=='__main__':
    start=time.time()
    data=np.load(root/f'fresh{s}.npz')['rows'][:,::4].reshape(-1,4*N+2)
    # Compile before launching the thread pool.
    from concurrent.futures import ThreadPoolExecutor
    print(propagate(data[:2]),time.time()-start,flush=True)
    with ThreadPoolExecutor(4) as pool:
        result=np.vstack(list(pool.map(propagate,np.array_split(data,80))))
    np.save(root/f'point_{s}.npy',result.reshape(32,-1,2))
    print('done',time.time()-start,flush=True)
