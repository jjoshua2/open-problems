# SPDX-License-Identifier: Apache-2.0
"""Shell-resolved differential response of each of the four spectral corners."""
import numpy as np
from base import box,positions,save,Path,fields,features,spectral,ids,weights
from size_eval import delta_fn
from spin_split import dp,read
import spin_lock as sl
def tangent(k,raw):
    n,r,u,L=box(k)
    s=1e6/(2*n*L**2)
    x,v=positions(raw,n)
    f,g=delta_fn(dict(enumerate(np.eye(8)/n)),np.zeros(8))(x,k)
    U=features(x,L,r)[1][:,:,ids]@spectral
    R=np.concatenate([v[:,:,None],U[:,:,None],g],axis=-1)
    out=[]
    for step in range(8):
        D,H=fields(x,np.zeros_like(v),n/26)[2:4]
        R=np.linalg.solve(np.eye(2*n)+H/8,R)
        x=x+D.reshape(x.shape)/8
        if step in [3,7]:
            for b in [.5,1.]:
                a=R[:,:,0]+b*R[:,:,1]
                out.append(2*s*(np.einsum('ni,nij->nj',a,R[:,:,2:])-np.einsum('ni,nij->nj',v,g)))
    return np.stack([2*f,out[0],out[2],out[1],out[3]],axis=1)

def inputs(name):
    if name=='control':return 'wave_data','50_P_25_25_22'
    if name=='outer':return 'spin26','50_P_45_5_22'
    if name=='polar':return 'wave_data','45_P_45_0_22'
    return 'spin26',sl.cells[name]
def make(name):
    folder,k=inputs(name)
    x=np.load(Path(folder,k+'.npz'))['rows']
    t=x.reshape(-1,x.shape[-1])
    z=np.vstack([tangent(k,t[i:i+40]) for i in range(0,len(t),40)]).reshape(24,80,5,8)
    np.savez_compressed(Path('spin26',name+'_jets.npz'),z=z)
    print(name,z.shape,flush=True)
def calculate(name):
    folder,k=inputs(name)
    v=np.load(Path('spin26',name+'_jets.npz'))['z']
    y=np.load(Path(folder,k+'_arms.npz'))['z'][1:5]
    def pieces(ix):
        a=v[ix].reshape(-1,5,8)
        obs=[]
        for j,u in enumerate(y):
            u=u[ix].reshape(-1,2)
            w=weights(u[:,0])
            e=u[:,1]
            obs.append([w@a[:,j+1],(w*(e-w@e))@a[:,0]])
        der=np.einsum('ij,jkl->kil',dp.mat,np.array(obs))
        return np.stack([*der,der.sum(0)])
    values=pieces(slice(None))
    jk=np.stack([pieces(np.arange(24)!=j) for j in range(24)])
    err=jk.std(0,ddof=1)*23/np.sqrt(24)
    n,r,u,L=box(k)
    # Reweight a synthetic linear integrand along each axis to check the exact first derivative.
    def cost(h):
        out=[]
        for m,b in enumerate(y):
            log=b[:,:,0,None]+v[:,:,0]*h
            w=np.exp(log-log.max((0,1)))
            w/=w.sum((0,1))
            out.append((w*(b[:,:,1,None]-b[:,:,1].mean()+h*v[:,:,m+1])).sum((0,1)))
        return dp.mat@np.array(out)
    h=1e-5
    dev=np.max(abs((cost(h)-cost(-h))/(2*h)-values[-1]))
    assert dev<1e-5,dev
    return dict(k=k,derivative=values,jackknife=err,check=dev)
if __name__=='__main__':
    import sys
    for name in sys.argv[1:]:
        make(name)
        d=calculate(name)
        print(name,np.round(d['derivative'][-1],2))
