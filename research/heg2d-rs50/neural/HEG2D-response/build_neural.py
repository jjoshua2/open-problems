# SPDX-License-Identifier: Apache-2.0
"""Joint energy polynomial for four response coefficients and a change of starting amplitude."""
from draw import rescale,densities
from sample26 import nb,nn,b,L,N,njit,prange,src
from energy26 import field,capped
from generate import features,chunk,fields,energy,dot,mul
from equations import unpack,evaluate
from response import spectral
import numpy as np
import time,hashlib
from pathlib import Path
durations=(.5,1.,1.5,2.)

@njit(cache=True,parallel=True)
def local(x,par,box):
    u,c,p,w,bb,a,bc,coeff=par
    y=np.empty((len(x),2*52+5))
    scale=1e6/(2*N*box**2)
    for i in prange(len(x)):
        kin,_,g,_=nb.kinetic_with_grad(x[i],u,c,p,bc)
        h,lap,_=nn.corr_derivs(x[i],w,bb,a)
        A,G,T=capped(field(x[i],c,coeff),4.)
        h+=.5*G
        lap+=.5*T
        y[i,0]=1e6*(kin*(L/box)**2+b.potential(x[i])/(N*box))-scale*(lap+2*np.dot(g,h)+np.dot(h,h))
        y[i,1]=A
        y[i,2]=-scale*(T+2*np.dot(g+h,G))
        y[i,3]=-scale*np.dot(G,G)
        y[i,4]=T
        y[i,5:57]=g+h
        y[i,57:]=G
    return y

def expand(x,rs,box,a,check):
    F,B=features(x,box,rs)
    ids=[0,1,6,7]
    F=F[:,ids]
    B=B[:,:,ids]
    u,G=a[:,5:57].copy(),a[:,57:].copy()
    s=1e6/(2*N*box**2)
    R=np.concatenate((u[:,:,None],B,G[:,:,None]),axis=2)
    y=x.copy()
    v=u.copy()
    vG=G.copy()
    ld=np.zeros(len(a))
    div=np.zeros_like(ld)
    divG=div.copy()
    out=[]
    for j in range(1,17):
        _,_,g,H,h=fields(y,v,1.)
        hG=fields(y,vG,1.)[4]
        J=np.eye(52)+H/8
        sign,d=np.linalg.slogdet(J)
        assert np.all(sign==1)
        ld+=d
        inv=np.linalg.inv(J)
        R=inv@R
        div+=np.einsum('nij,nij->n',inv,h)/8
        divG+=np.einsum('nij,nij->n',inv,hG)/8
        v=mul(J,v)
        vG=mul(J,vG)
        y+=g.reshape(y.shape)/8
        if j%4:continue
        t=j/8
        r,U,V=R[:,:,0],t*R[:,:,1:5],R[:,:,5]
        e=a[:,0]+s*(dot(r,r)-dot(u,u)-div)+1e6*(energy(y,box)-energy(x,box))
        M=2*s*(np.einsum('ni,nij->nj',r,U)-t*np.einsum('ni,nij->nj',u,B))
        dM=a[:,2]+s*(2*dot(r,V)-2*dot(u,G)-divG)
        K=s*(U.transpose(0,2,1)@U)
        cross=s*(np.einsum('ni,nij->nj',V,U)-t*np.einsum('ni,nij->nj',G,B))
        dK=a[:,3]+s*(dot(V,V)-dot(G,G))
        out.append(np.column_stack([ld,e,t*F,M,K[:,*np.triu_indices(4)],dM,dK,cross]))
    z=np.stack(out,axis=1)
    if check:
        for delta in [-.5,0.,.5]:
            w=u+delta*G
            base=a[:,0]+delta*a[:,2]+delta**2*a[:,3]
            old=chunk(N,rs,box,1.,x,w,w,base,2*delta*a[:,1],False)[:,1,:]
            old=evaluate(unpack(old[None]),np.array([5/3,1.,0.,0.,0.,0.,-.75,4.]))
            new=evaluate(reduce(z[None,:,1],a[None,:,:4],delta),spectral)
            np.testing.assert_allclose(old,new,rtol=0.,atol=1.e-7)
    return z

def reduce(z,a,delta):
    l=z[:,:,0]+2*delta*a[:,:,1]
    e=z[:,:,1]+delta*z[:,:,20]+delta**2*z[:,:,21]
    M=z[:,:,6:10]+2*delta*z[:,:,22:]
    K=np.empty((*e.shape,4,4))
    i,j=np.triu_indices(4)
    K[:,:,i,j]=K[:,:,j,i]=z[:,:,10:20]
    return l,e,z[:,:,2:6],M,K

def generate(rs):
    raw=np.load(f'draws/n{rs}.npz')
    y=raw['y']
    x=y[:,:,:52].copy().reshape(-1,26,2)
    box=L*rs/50
    a=local(x,rescale(rs),box)
    assert str(raw['sha'])==hashlib.sha256(src.read_bytes()).hexdigest()
    z=np.vstack([expand(x[i:i+32],rs,box,a[i:i+32],i==0) for i in range(0,len(a),32)])
    assert np.isfinite(z).all() and np.isfinite(a).all()
    shaped=z.reshape(*y.shape[:2],4,26)
    for j in range(4):
        np.savez_compressed(f'archive/n{rs}_{j}.npz',z=shaped[:,:,j])
    np.savez_compressed(f'archive/n{rs}.npz',a=a[:,:4].reshape(*y.shape[:2],4),
                     probes=y[:,::30],grad=a.reshape(*y.shape[:2],-1)[:,::30,5:],
                     rates=raw['rates'],sha=raw['sha'],seed=raw['seed'])
if __name__=='__main__':
    Path('archive').mkdir(exist_ok=True)
    start=time.process_time()
    for rs in densities:
        generate(rs)
        print(rs,time.process_time()-start,flush=True)
