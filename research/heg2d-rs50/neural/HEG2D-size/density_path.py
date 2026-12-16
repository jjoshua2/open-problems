# SPDX-License-Identifier: Apache-2.0
"""Response of the completed size-transfer trials, no new draws. Retrospective."""
from base import *
from state_capped import _g_shells
import tangent as tn, forecast_new as fw
from path_derivative import mat,labels
from kernel35 import poly,der

cases={'half':'37_P_37_0_30','common':'42_P_21_21_30','long29':'29_P_29_0_30'}
def terms(x,k,p):
    n,r,up,L=box(k)
    H=float(p['cutoff'])
    i,j=np.triu_indices(n,1)
    same=(i<up)==(j<up)
    gamma=np.where(same,1/3,1.)
    v=x[:,i]-x[:,j]
    v-=np.rint(v)
    R=np.linalg.norm(v,axis=2)
    z=np.minimum(R*L/H,1.)
    def coeff(a,g):
        return np.insert(a,1,(3*H**2*a[0]-g)/H**3)*H**np.arange(3,12)
    c=np.where(same[:,None],coeff(p['u_par'],1/3),coeff(p['u_anti'],1.))
    u=np.zeros_like(R)
    du=u.copy()
    for a in c.T[::-1]:
        du=du*z+u
        u=u*z+a
    def radial(f,g):
        return f.sum(1),aggregate(n,i,j,v*(g*L/(H*R))[:,:,None])
    a=radial(u*(z-1)**3,(z-1)**2*(3*u+(z-1)*du))
    gs=_g_shells(1.,len(p['p']))
    b=modes(x,np.vstack(gs),np.repeat(p['p'],[len(g) for g in gs]))
    C=radial(gamma*H*poly(z)*(z-1)**3,gamma*H*der(z))
    return tuple(i+j for i,j in zip(a,b)),C

def compute(folder,k):
    raw=np.load(Path(folder,k+'.npz'))['rows']
    f=raw.reshape(-1,raw.shape[-1])
    p=dict(np.load(Path(folder,'parameters.npz' if folder=='long29' else k+'_model.npz')))
    def directions(x,key):
        return [tuple(y/2 for y in pair) for pair in terms(x,key,p)]
    prev=tn.directions
    try:
        tn.directions=directions
        a=np.vstack([tn.batch(k,f[i:i+32],i==0) for i in range(0,len(f),32)])
    finally:tn.directions=prev
    z=a.reshape(24,80,4,-1)
    test=np.load(Path(folder,k+'_arms.npz'))['z'][1:5]
    np.testing.assert_allclose(z[:,:,:,:2],test.transpose(1,2,0,3),rtol=0,atol=1e-7)
    n,r,up,L=box(k)
    def shifted(h):
        t=np.exp(h)
        def shift(x,key):
            return tuple((np.sqrt(t)-1)*u+(t-np.sqrt(t))*c for u,c in zip(*terms(x,key,p)))
        orig=fw.box,fw.shift
        try:
            fw.box=lambda key:(n,r*t,up,L*t)
            fw.shift=shift
            raw0=f[:32].copy()
            raw0[:,0]=(raw0[:,0]-1e6*raw0[:,1])*4+2e6*raw0[:,1]
            raw0[:,1]*=2
            out=fw.batch(k,raw0,True)[:,1:5]
        finally:fw.box,fw.shift=orig
        return mat@np.array([(weights(b[:,0])*b[:,1]).sum() for b in out.transpose(1,0,2)])
    h=1.e-4
    err=abs((shifted(h)-shifted(-h))/(2*h)-moments(a[:32])[1].sum(1)).max()
    assert err<.0003,err
    Path('paths').mkdir(exist_ok=True)
    np.savez_compressed(Path('paths',folder+'.npz'),z=z,error=err)

def moments(rows):
    data=[]
    for b in rows.transpose(1,0,2):
        w=weights(b[:,0])
        E=w@b[:,1]
        d=w@(b[:,6:]+(b[:,1]-E)[:,None]*b[:,2:6])
        data.append(np.r_[E,d])
    a=mat@np.array(data)
    return a[:,0],a[:,1:]

def projection(z):
    c,d=moments(z.reshape(-1,4,z.shape[-1]))
    s=d.sum(1)
    alpha=-s[2]/c[2]
    # Derivatives with respect to log rs. Shared intensity times independent ratios.
    out=dict(cost=c,slope=s,alpha=[-d[2,:2].sum()/c[2],-d[2,:3].sum()/c[2],alpha],
             carrier=d[:,3],ratio_slope=(s+alpha*c)/c[2])
    for dest in [20,40]:
        h=np.log(dest/30)
        out['response'+str(dest)]=np.exp(-alpha*h)*(c+h*(s+alpha*c))
        out['fixed'+str(dest)]=np.exp(-4*h/3)*c
    return out

def report(folder):
    file=np.load(Path('paths',folder+'.npz'))
    z=file['z']
    a=projection(z)
    loo=[projection(np.delete(z,i,0)) for i in range(24)]
    out={j:np.column_stack([v,np.std([q[j] for q in loo],axis=0,ddof=1)*23/np.sqrt(24)]) for j,v in a.items()}
    out['derivative_error']=float(file['error'])
    print(folder,'alpha',out['alpha'].round(3),'carrier',out['carrier'].round(3),'20',out['response20'].round(2),'40',out['response40'].round(2),flush=True)
    return out
if __name__=='__main__':
    for folder,k in cases.items():compute(folder,k)
    save('density_path.json',{j:report(j) for j in cases})
