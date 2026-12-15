# SPDX-License-Identifier: Apache-2.0
"""Select low-dimensional geometric amplitude controls and a finite-displacement refit."""
from geometry_fields import *
from scipy.optimize import minimize_scalar
from replay_triads import pair,stats,combine
def load_data(s):
    return dict(np.load(results/f'work{s}.npz'))
def value(z,d):
    l=z['log']+2*z['basis']@d
    e=z['energy']+z['lin']@d+np.einsum('ni,i->n',z['quad']@d,d)
    return np.stack([l,e],1).reshape(24,400,2)
def moment(z,d):
    l,e=value(z,d).reshape(-1,2).T
    w=np.exp(l-l.max()); w/=w.sum()
    e=e-w@e
    f=2*z['basis']
    f=f-w@f
    c=z['lin']+2*z['quad']@d
    grad=w@(c+f*e[:,None])
    cross=f.T@(w[:,None]*c)
    H=2*np.einsum('n,nij->ij',w,z['quad'])+cross+cross.T+f.T@((w*e)[:,None]*f)
    return grad,H,f.T@(w[:,None]*f)
def directions():
    z=np.zeros(len(active)+2)
    d=z.copy();d[:12]=amp
    half=z.copy();half[-2]=.5
    div=z.copy();div[-1]=.5
    pure=z.copy();pure[:12]=-p/np.sqrt(26)
    a,b,c=(K[abc[:,starts]]/(2*np.pi))
    cross=a[:,0]*b[:,1]-a[:,1]*b[:,0]
    ratio=12*cross**2/((a*a+b*b+c*c).sum(1)**2)
    shape=pure.copy();shape[:12]*=(1-ratio)
    return dict(bare=z,joint=d,unitary=-half,reverse=half,linear=div,triples=pure,anisotropy=shape)
def scalar(dataset,d):
    terms=[]
    for z in dataset:
        terms.append((z['log'],z['energy'],z['basis']@d,z['lin']@d,(z['quad']@d)@d))
    def loss(t):
        return np.mean([np.average(e+t*(a+t*b),weights=np.exp(l+2*t*f)) for l,e,f,a,b in terms])
    return minimize_scalar(loss,method="bounded",bounds=(-2,2),options={'xatol':1e-8}).x
def fit():
    data=[load_data(s) for s in trainids]
    models=directions()
    for tag in ('reverse','triples','anisotropy'):
        t=scalar(data,models[tag])
        print('multiplier for',tag,t)
        models[tag+'_fit']=t*models[tag]
    d=models['joint']
    g,H,C=[np.mean(a,0) for a in zip(*(moment(z,d) for z in data))]
    for tag,n in [('refit12',12),('refit29',29)]:
        h=H[:n,:n];cov=C[:n,:n]
        mat=h+.12*np.diag(h.diagonal())+15*cov
        assert np.linalg.eigvalsh(mat).min()>0
        a=-np.linalg.solve(mat,g[:n])
        print(tag,'change sd',np.sqrt(a@cov@a))
        assert np.sqrt(a@cov@a)<.2
        b=d.copy();b[:n]+=a
        models[tag]=b
    for tag,c in models.items():
        contrast=[pair(value(z,c),value(z,d)) for z in data]
        print(tag,np.round(combine(contrast),6))
    path=results/'frozen.npz'
    if path.exists():
        for name,vec in models.items():np.testing.assert_allclose(vec,np.load(path)[name],rtol=0,atol=2.e-5)
    else:
        np.savez(path,**models)
    np.savez(results/'moments.npz',force=g,hessian=H,cov=C,p=p,amp=amp)
if __name__=='__main__':fit()
