# SPDX-License-Identifier: Apache-2.0
"""Cross-run gradient power in a metric learned on separate data."""
import adjust_plan as ap
import numpy as np
from first_train import batch,initial,Path,sys
from base import weights,save
from length_fit import folder
runs=['longa','longb','newlong']
def data(name):
    if name=='newlong':
        x=np.load('adjust/newlong.npz')['data']
        from adjust_score import trials
        a,_,_=trials(name)
        return x[:,:,:52].reshape(-1,26,2).copy(),a['base'],a['shape']
    x=np.load('first/'+name+'.npz')['x']
    a=np.load('first/'+name+'_map.npz')
    return x[:,:,:52].reshape(-1,26,2).copy(),a['ref'],a['shape']
def grad(z,f,l):
    w,e=z.reshape(-1,2).T
    p=weights(w)
    m=p@e
    a=np.column_stack([np.ones(len(e)),e-m,f,l+2*(e-m)[:,None]*f])
    s=(p[:,None]*a).reshape(24,80,-1).sum(1)
    def d(t):
        v=t/t[...,0,None]
        return v[...,2+ap.width:]-2*v[...,1,None]*v[...,2:2+ap.width]
    return d(s.sum(0)),d(s.sum(0)-s)
def build(name):
    x,z,shape=data(name)
    u=batch(x,initial('warm'))[2]
    a=ap.read('plan')['arms']['shape']
    b=np.array(a['b'])
    F,L,A=[],[],[]
    for i in range(0,len(x),32):
        f,l,h,_=ap.block(x[i:i+32],u[i:i+32],False,50)
        v,g=ap.cap(f@b-a['offset'])
        hb=h@b
        test=np.stack([2*v,g*(l@b+g*(hb@b))],1)
        np.testing.assert_allclose(test,(shape-z).reshape(-1,2)[i:i+32],atol=1e-7,rtol=0)
        F.append(f[:,:ap.width])
        L.append(l[:,:ap.width])
        A.append((l+2*g[:,None]*hb)[:,:ap.width])
    f=np.vstack(F)
    d,j=grad(z,f,np.vstack(L))
    e,k=grad(shape,f,np.vstack(A))
    np.savez_compressed(folder/(name+'_force.npz'),d=[d,e],jk=[j,k])
    print(name,'ready',flush=True)
def basis():
    t=np.load('adjust/source.npz')
    return {k:h[:ap.width] for k,h in ap.directions(t).items()}
def power():
    out={}
    for i,label in enumerate(['base','shape']):
        out[label]={}
        t=[np.load(folder/(n+'_force.npz')) for n in runs]
        for k,H in basis().items():
            a=np.stack([v['d'][i]@H/2 for v in t])
            j=np.stack([v['jk'][i]@H/2 for v in t])
            M=a@a.T
            C=np.stack([np.atleast_2d(np.cov(y.T))*23**2/24 for y in j])
            # First-order covariance of each mean score. Independent run products.
            # For each pair X,Y, Var(X.Y) = mu_X' C_Y mu_X + mu_Y' C_X mu_Y + tr(C_X C_Y).
            # Use observed means in linear terms (conservative plug-in).
            var=sum((a.sum(0)-x)@c@(a.sum(0)-x) for x,c in zip(a,C))
            pairs=[(0,1),(0,2),(1,2)]
            quad=sum(np.sum(C[x]*C[y]) for x,y in pairs)
            cross=[M[x,y] for x,y in pairs]
            out[label][k]=dict(rank=H.shape[1],square=np.diag(M),noise=np.trace(C,axis1=1,axis2=2),
                 cross=cross,mean=np.mean(cross),scale=np.sqrt(var+quad)/3,null_scale=np.sqrt(quad)/3)
    return out
if __name__=='__main__':
    for n in runs:build(n)
    s=power()
    save(folder/'power.json',s)
