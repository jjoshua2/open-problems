import numpy as np
from scipy.sparse.linalg import LinearOperator,eigsh
from scipy.linalg import eigh
from itertools import product
from pathlib import Path
from prior_screen import D,edges
import argparse,json
def operators(dim,n):
    z=np.arange(dim**n);powers=np.array([dim**i for i in range(n)])
    digits=z[:,None]//powers[None,:]%dim
    s=(dim-1)/2;m=digits.sum(axis=1)-s*n
    d=dim**n
    norm=4 if dim==2 else 1
    # physical z, and normalized raising (spin1 S+ / sqrt(2)).
    hz=[];hp=[]
    for i in range(n):
        hz.append(np.diag(digits[:,i]-s))
        p=np.zeros((d,d));idx=z[digits[:,i]<dim-1];p[idx+powers[i],idx]=1
        hp.append(p)
    ring=np.zeros((d,d))
    for i in range(n):
        j=(i+1)%n
        ring+=hz[i]@hz[j]+(hp[i]@hp[j].T+hp[i].T@hp[j])*(.5 if dim==2 else 1.)
    return m,ring,hz,hp
def basis(dim,cap):
    m,ring,hz,hp=operators(dim,6)
    inp=np.load('spin1_12.npz' if dim==3 else '../qmbl_ruby_triplet_upper/triangle18.npz')
    N=len(inp['sites']);v=np.zeros(dim**N);v[inp['ss']]=inp['q']
    v=v.reshape([dim]*N,order='F')
    # cyclic site rotation symmetrization of ring marginals
    rho=np.zeros((dim**6,dim**6))
    for i in range(N//6):
        ids=list(range(6*i,6*i+6));rest=[k for k in range(N) if k not in ids]
        a=v.transpose(ids+rest).reshape(dim**6,-1);q=a@a.T
        q=q.reshape([dim]*12)
        for shift in range(6):
            t=list(range(shift,6))+list(range(shift))
            rho+=q.transpose(t+[x+6 for x in t]).reshape(dim**6,dim**6)/(6*(N//6))
    rho=(rho+rho[::-1,::-1])/2
    Vs=[];weights=[];Ms=[]
    for M in range(0,(dim-1)*3+1):
        idx=np.flatnonzero(m==M);A=rho[np.ix_(idx,idx)]
        if M==0:
            seen=set();sectors=[[],[]]
            for i in range(len(idx)):
                j=len(idx)-1-i
                if i in seen:continue
                seen.update([i,j]);u=np.zeros(len(idx));u[i]=1
                if i==j:sectors[0].append(u);continue
                w=u.copy();u[j]=1;w[j]=-1
                sectors[0].append(u/np.sqrt(2));sectors[1].append(w/np.sqrt(2))
            for sec in sectors:
                if not sec:continue
                W=np.column_stack(sec);e,q=eigh(W.T@A@W)
                for j in np.argsort(e)[::-1][:min(cap,len(e))]:
                    vv=np.zeros(len(m));vv[idx]=W@q[:,j]
                    Vs.append(vv);weights.append(-e[j]);Ms.append(0)
        else:
            e,q=eigh(A)
            for j in np.argsort(e)[::-1][:min(cap,len(e))]:
                vv=np.zeros(len(m));vv[idx]=q[:,j]
                Vs.extend([vv,vv[::-1].copy()]);weights.extend([-e[j]]*2);Ms.extend([M,-M])
    return np.column_stack(Vs),np.array(weights),np.array(Ms),ring,hz,hp
def screen(dim,cap,nring,Kmax):
    V,E,M,H,z,p=basis(dim,cap)
    # cut by exact opposite-m pairs; energies sorted, cap total states
    order=np.argsort(E,kind='stable')
    idx=order[:Kmax]
    # ensure include complete flip partners
    for i in list(idx):
        if M[i]:
            j=np.argmax(abs(V.T@V[::-1,i]));assert abs(abs(V[:,j]@V[::-1,i])-1)<1e-6
            if j not in idx:idx=np.r_[idx,j]
    V=V[:,idx];E=E[idx];M=M[idx];K=len(idx)
    Z=[V.T@a@V for a in z];P=[V.T@a@V for a in p];Hr=V.T@H@V
    # enforce exact orthogonality to numerical precision
    assert np.max(abs(V.T@V-np.eye(K)))<1e-8
    if nring==3: R=[(0,0),(1,0),(0,1)]
    elif nring==4:R=list(product(range(2),range(2)))
    elif nring==6:R=list(product(range(3),range(2)))
    ix={t:i for i,t in enumerate(R)}
    inter=[]
    for i,(x,y) in enumerate(R):
        for k,(u,v) in enumerate(D[:3]):
            yx=(x+u,y+v)
            if yx in ix:inter.append((i,ix[yx],k))
    # full tensor action with total m=0 subspace mask
    N=K**nring
    assert N<=4_000_000
    msum=np.zeros([K]*nring)
    for i in range(nring):
        sh=[1]*nring;sh[i]=K;msum+=M.reshape(sh)
    ii=np.flatnonzero(msum.ravel()==0)
    def action(A,T,axis):
        return np.moveaxis(np.tensordot(A,T,axes=(1,axis)),0,axis)
    # H is projected spin invariant, only need total m subspace
    ef=np.zeros([K]*nring)
    for i in range(nring):
        sh=[1]*nring;sh[i]=K;ef+=E.reshape(sh)
    diag=ef
    # use exact numerical diagonal H within e spaces, error bounded in later exact proof independent of optimization
    def mv(v):
        T=np.zeros(N);T[ii]=v;T=T.reshape([K]*nring)
        W=np.zeros_like(T)
        for i in range(nring):W+=action(Hr,T,i)
        for i,j,k in inter:
            A=Z[k]+Z[(k+1)%6];B=Z[(k+3)%6]+Z[(k+4)%6]
            C=P[k]+P[(k+1)%6];D1=P[(k+3)%6]+P[(k+4)%6]
            W+=action(A,action(B,T,j),i)
            fac=.5 if dim==2 else 1.
            W+=fac*(action(C,action(D1.T,T,j),i)+action(C.T,action(D1,T,j),i))
        return W.ravel()[ii]
    op=LinearOperator((len(ii),)*2,matvec=mv,dtype=float)
    eig,vec=eigsh(op,k=1,which='SA',tol=1e-9)
    C=np.zeros(N);C[ii]=vec[:,0];C=C.reshape([K]*nring)
    # global reversal explicit via signed/permuted basis; symmetrize C
    F=V.T@V[::-1,:]
    assert np.max(abs(abs(F).sum(axis=0)-1))<1e-6
    Cr=C
    for i in range(nring):Cr=action(F,Cr,i)
    parity=1 if np.vdot(C,Cr)>=0 else -1
    C=C+parity*Cr;C/=np.linalg.norm(C)
    print('dim',dim,'K',K,'nring',nring,'inter',len(inter),'m0',len(ii),'energy',eig[0]/(6*nring), 'parity',parity,flush=True)

for K in (24,28,32):screen(3,10,4,K)
