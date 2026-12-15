# SPDX-License-Identifier: Apache-2.0
"""Restrict the displacement potential and log amplitude to polynomial-Gaussian pairs."""
from radial_multi import *
def basis(z,order,width,spin=False):
    m=len(z[3]);i=np.arange(17)+(m//2 if spin else 0)
    modes=np.load(root/'gram_full642817.npz')['modes'][i]
    deg=np.where((modes[:,1]==modes[:,2])|(modes[:,2]==0),2,4)
    t=z[5][i]/((2*np.pi)**2*width)
    P=np.eye(m)[:,i]
    B=np.stack([deg*t**j*np.exp(-t) for j in range(order)],axis=1)
    return np.block([[P@B,np.zeros((m,order))],[np.zeros((m,order)),P@(B*t[:,None])]])
def shape(z,order,width=4,lam=.01,spin=0,spinlam=.08,coeff=False):
    f,h,c=z[:3]
    m=len(z[3])
    V=basis(z,order,width)
    D=np.ones(2*m)*lam
    if spin:
        V=np.column_stack([V,basis(z,spin,6,True)])
        D.reshape(2,-1)[:,m//2:]=spinlam
    R=h+(np.diag(np.diag(h))+20/.15*c)*np.sqrt(np.outer(D,D))
    T=V.T@R@V
    np.linalg.cholesky(T)
    alpha=-np.linalg.solve(T,V.T@f)
    return alpha if coeff else V@alpha
def screen():
    z=moments()
    splits=[(moments('full',[i for i in trainids if i!=s]),moments('full',[s])) for s in trainids]
    for spin in [0,1,2,3]:
        for order in [1,2,3,4,6]:
            rows=[]
            for l in [.0025,.005,.01,.02,.04]:
                fun=lambda a:shape(a,order,4,l,spin)
                cv=[loss(b,fun(a))[0] for a,b in splits]
                rows.append([np.mean(cv),l,*loss(z,fun(z)),*cv])
            print(spin,order,np.round(min(rows),3))
if __name__=='__main__':screen()
