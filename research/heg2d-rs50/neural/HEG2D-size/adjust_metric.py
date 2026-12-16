# SPDX-License-Identifier: Apache-2.0
"""Predict the part of a feature outside a reference tangent. All arrays use log-amplitude units."""
from adjust_features import *
n=len(labels)
ii,jj=np.triu_indices(n)
def full(h):
    a=np.empty((*h.shape[:-1],n,n))
    a[...,ii,jj]=a[...,jj,ii]=h
    return a
def bank(name):
    t=np.load(cache/(name+'.npz'))
    return (t['Z'],t['F'],t['L'],np.load(cache/(name+'_h.npy'),mmap_mode='r'),t['P'])
def values(bank,coef):
    z,f,l,h,p=bank
    b=np.atleast_2d(coef)
    quad=(b[:,ii]*b[:,jj])*np.where(ii==jj,1.,2.)
    E=l@b.T+h@quad.T
    W=2*f@b.T
    return z[None]+np.stack([W.T,E.T],axis=-1).reshape(len(b),*z.shape)
def moments(bank):
    Z,f,l,h,_=bank
    z,e=Z.reshape(-1,2).T
    w=weights(z)
    def sums(m):
        return (m*w[:,None]).reshape(len(Z),-1,m.shape[1]).sum(1)
    a=sums(np.column_stack([np.ones(len(e)),e,f,l+2*e[:,None]*f]))
    b=sums(h)
    def stats(a,b):
        norm=a[...,0,None]
        mu=a[...,1,None]/norm
        d=(a[...,2+n:]-2*mu*a[...,2:2+n])/norm
        return d,full(b/norm)
    A,B=a.sum(0),b.sum(0)
    d,K=stats(A,B)
    dk,kk=stats(A-a,B-b)
    return dict(d=d,K=K,djk=dk,Kjk=kk)
def combine(*args):
    size=len(args)
    d,K=[np.mean([a[k] for a in args],axis=0) for k in ['d','K']]
    return dict(d=d,K=K,djk=np.vstack([d+(a['djk']-a['d'])/size for a in args]),
                Kjk=np.concatenate([K+(a['Kjk']-a['K'])/size for a in args]))
def err(y):
    a=y.reshape(-1,24,*y.shape[1:])
    return np.sqrt(np.sum(a.var(axis=1,ddof=1),axis=0))*23/np.sqrt(24)
def residual(K,old,novel,cut=1.e-8):
    # Work in normalized coordinates so rescaling individual columns is harmless.
    I=np.eye(len(K))
    X=I[:,old]
    Y=I[:,novel]
    G=X.T@K@X
    scale=np.sqrt(np.diag(G)).clip(min=1.e-14)
    c=G/np.outer(scale,scale)
    lam,U=np.linalg.eigh(c)
    sel=lam>cut*lam.max()
    T=(U[:,sel]/scale[:,None])/np.sqrt(lam[sel])
    H=X@T
    return Y-H@(H.T@K@Y),H
def predict(t,R):
    k=np.sum(R*(t['K']@R),0)
    d=t['d']@R
    errd=err(t['djk']@R)
    return k,d,errd
def scan(t):
    R,H=residual(t['K'],list(range(width)),list(range(width,n)))
    k,d,se=predict(t,R)
    ratio=k/np.diag(t['K'])[width:]
    assert abs(ratio[0])<1.e-8
    return dict(R=R,k=k,d=d,se=se,fraction=ratio,rank=H.shape[1])
def save_metric(name):
    v=moments(bank(name))
    np.savez_compressed(cache/(name+'_m.npz'),**v)
    return v
def get(name):
    file=cache/(name+'_m.npz')
    return dict(np.load(file)) if file.exists() else save_metric(name)
def printscan(t):
    a=scan(t)
    print('rank',a['rank'])
    for i,k in enumerate(new[1:],1):
        print(k,*np.round([a['fraction'][i],a['d'][i]/a['se'][i],a['d'][i]**2/(4*a['k'][i]),-.5*a['d'][i]/a['k'][i]],5))
if __name__=='__main__':
    printscan(combine(*(get(k) for k in sys.argv[1:])))
