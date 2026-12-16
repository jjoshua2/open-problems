# SPDX-License-Identifier: Apache-2.0
"""Change the source cusp primitive at fixed nodes and fixed target map."""
from transfer import *
import sys

def negative(x,k):
    n,r,up,L=box(k)
    i,j=np.triu_indices(n,1)
    gamma=np.where((i<up)==(j<up),1/3,1.)
    v=x[:,i]-x[:,j]
    v-=np.rint(v)
    R=np.linalg.norm(v,axis=-1)
    z=np.maximum(1-2*R,0.)
    grad=gamma*L*z**10/np.maximum(R,1e-30)
    return -(gamma*L/22*z**11).sum(1),aggregate(n,i,j,grad[:,:,None]*v)

def alt_params(k,beta):
    n,r,up,L=box(anchor(k))
    t=dims(k)[1]/r
    q=t**beta
    z=transferred(k,beta)
    for spin,gamma in [('par',1/3),('anti',1.)]:
        key='u_'+spin
        j=np.r_[0,2:9]
        c=gamma*L/22*(-1.)**j*np.array([comb(8,int(i)) for i in j])
        z[key]=(q*params(anchor(k))[key]*(L/2)**(j+3)+(t-q)*c)/(L*t/2)**(j+3)
    return z

def shift_alt(x,k,beta):
    src=anchor(k)
    t=dims(k)[1]/15.
    return tuple((t**beta-1)*(a+b)+(t-t**beta)*c
                 for a,b,c in zip(radial_j(x,src),planes(x,src),negative(x,src)))

models={'original':(.5,0),'no_bulk':(0.,1),'weak':(1/3,1),'half':(.5,1),
        'two_thirds':(2/3,1),'three_quarters':(.75,1),'linear':(1.,1),
        'half_mix':(.5,.5),'power_only':(2/3,0)}
def deltas(x,k,ref='original'):
    src=anchor(k)
    t=dims(k)[1]/15
    def coeff(label):
        beta,b=models[label]
        q=t**beta
        return np.array([q,(t-q)*(1-b),(t-q)*b])
    mat=np.stack([coeff(label)-coeff(ref) for label in models],axis=1)
    return [(np.stack([a+b,c,d],axis=-1)@mat) for a,b,c,d in zip(
        radial_j(x,src),planes(x,src),contact(x,src),negative(x,src))]

def batch2(k,raw,ref='original'):
    n,r,up,L=box(k)
    x,u=positions(raw,n)
    s=1e6/(2*n*L**2)
    F,G=features(x,L,r)
    f,g=F[:,ids]@reciprocal(r),G[:,:,ids]@reciprocal(r)
    C,Q=gauss(x,L,up,r/4)
    a,b=deltas(x,k,ref)
    w=np.concatenate([(u+g)[:,:,None],Q[:,:,None],b],axis=-1)
    v=u.copy()
    y=x.copy()
    ld=np.zeros(len(x))
    div=ld.copy()
    for j in range(8):
        D,H,T=fields(y,v,n/26)[2:5]
        J=np.eye(2*n)+H/8
        sg,l=np.linalg.slogdet(J)
        assert (sg==1).all()
        ld+=l
        inv=np.linalg.inv(J)
        w=inv@w
        div-=np.einsum('nij,nij->n',inv,T)/8
        y+=D.reshape(x.shape)/8
        v=mul(J,v)
    Y,dY=gauss(y,L,up,r/4)
    intercept=raw[:,0]+1e6*(energy(y,L)-energy(x,L))+s*(div-dot(u,u)-2*dot(u,g))
    out=[np.stack([2*a,raw[:,0,None]+s*np.sum(b*b,1)],axis=-1)]
    linear=intercept[:,None]-2*s*np.einsum('ni,nij->nj',u,b)
    for h in [0,1]:
        grad=(w[:,:,0]+h*(dY-w[:,:,1]))[:,:,None]+w[:,:,2:]
        log=(ld+2*f+2*h*(Y-C))[:,None]+2*a
        e=linear+s*(np.sum(grad*grad,1)-2*h*(dot(v,dY)-dot(u,Q))[:,None])
        out.append(np.stack([log,e],axis=-1))
    return np.stack(out,axis=1)

def explore(k,ref='original'):
    raw=raw_data(k)['rows']
    xx=raw.reshape(-1,raw.shape[-1])
    z=np.vstack([batch2(k,xx[i:i+32],ref) for i in range(0,len(xx),32)]).reshape(*raw.shape[:2],3,len(models),2)
    np.savez_compressed('cache/'+k+'_carrier.npz',z=z)
    return summarize(k,z,ref)

def summarize(k,z,ref='original'):
    j=list(models).index(ref)
    if Path('observations',k+'.npz').exists():
        np.testing.assert_allclose(z[:,:,:,j],np.load('observations/'+k+'.npz')['z'][[0,5,7]].transpose(1,2,0,3),atol=1e-7,rtol=0)
    results={}
    for i,key in enumerate(models):
        d={}
        for m,label in enumerate(['base','rec','rec_fix']):
            y=z[:,:,m,i]
            d[label]=change(y,z[:,:,m,j],i!=j)
            d[label]['energy']=stats(y)[0]
        d['outer']=change(z[:,:,2,i],z[:,:,1,i],True)
        results[key]=d
        print(k,key,*[np.round([*d[label]['gain'],d[label]['ess'],d[label]['peak']],2) for label in ['base','rec','outer']],flush=True)
    return results

if __name__=='__main__':
    save('carrier.json',{k:explore(k) for k in new})
