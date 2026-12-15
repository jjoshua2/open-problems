# SPDX-License-Identifier: Apache-2.0
"""Coherently sum a finite subgroup of translations, using orbit-conditioned weights."""
from crystal_order import *
def grid(X,n):
    y=X[:13]-X[0]
    y-=np.rint(y)
    a,b=min(((a,b) for a in y for b in y if abs(13*abs(a[0]*b[1]-a[1]*b[0])-1)<1.e-8),
            key=lambda r:r[0]@r[0]+r[1]@r[1])
    for u in [a,b]:
        for i,x in enumerate(X):
            diff=X-x-u
            same=np.argmin(np.linalg.norm(diff-np.rint(diff),axis=1))
            assert (same//13)==(i//13) and np.linalg.norm(diff[same]-np.rint(diff[same]))<1e-8
    return np.array([(a*i+b*j)/n for i in range(n) for j in range(n)])
@njit
def determinant(c,sites,gamma,grad):
    log=0.;sgn=1.
    T=0.
    for off in (0,13):
        phi=np.empty((13,13))
        for i in range(13):
            for j in range(13):phi[i,j]=np.exp(-gamma*dist(c[off+i],sites[off+j]))
        sg,ld=np.linalg.slogdet(phi)
        sgn*=sg;log+=ld
        if sg==0:return 0.,0.,0.
        inv=np.linalg.inv(phi)
        for i in range(13):
            for j in range(13):
                z=inv[j,i]*phi[i,j]
                for u in range(2):
                    g=-gamma*(c[off+i,u+2]*sites[off+j,u]-c[off+i,u]*sites[off+j,u+2])/pi
                    l=-2*gamma*(c[off+i,u]*sites[off+j,u]+c[off+i,u+2]*sites[off+j,u+2])
                    T+=z*(l+g*g+2*g*grad[off+i,u])
    return sgn,log,-scale*T
@njit(parallel=True)
def project(xs,S,a,raw):
    out=np.empty((len(xs),4))
    for k in prange(len(xs)):
        x=xs[k];c=table(x)
        grad=np.zeros((26,2))
        for i in range(1,26):
            for j in range(i):
                d=dist(c[i],c[j])
                val=0.
                for h in range(M-1):val-=a[h]*B[h]*np.exp(-B[h]*d)
                for u in range(2):
                    y=val*(c[i,u+2]*c[j,u]-c[i,u]*c[j,u+2])/pi
                    grad[i,u]+=y;grad[j,u]-=y
        logs=np.empty(len(S));sgn=np.empty(len(S));energies=np.empty(len(S))
        for j in range(len(S)):
            sgn[j],logs[j],energies[j]=determinant(c,S[j],np.exp(a[-1]),grad)
        r=sgn*np.exp(logs-logs.max())
        E=energies+raw[k]-energies[0]
        # orbit averages of the unprojected and projected local energy
        out[k,0]=0.
        out[k,1]=(E@(r*r))/(r@r)
        out[k,2]=2*np.log(abs(r.sum()))-np.log(len(S)*(r@r))
        out[k,3]=(E@r)/r.sum()
    return out
def run(name,seed,n,skip):
    X,Q=sites(name)
    trans=grid(X,n) if name!="relaxed" else np.array([(i/n,j/n) for i in range(n) for j in range(n)])
    st=np.stack([table(X+t) for t in trans])
    a=np.array(json.loads((root/f'{name}.json').read_text())['a'])
    z=np.load(root/f'xtal{seed}.npz')
    x=z['x'][:,::skip].reshape(-1,26,2)
    e=z['e'][:,::skip].ravel()
    res=project(x,st,a,e).reshape(24,-1,4)
    assert np.isfinite(res).all()
    y=np.exp(res[:,:,2]);E=res[:,:,3]
    print(name,seed,n,skip,res[:,:,1].mean(),np.average(E,weights=y),y.mean(),y.std(),flush=True)
    np.save(root/f'proj{seed}_{n}.npy',res)
if __name__=='__main__':
    for name,seed in [('oblique',644813),('square',644814)]:
        run(name,seed,12,1)
        run(name,seed,20,10)
