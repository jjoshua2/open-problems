# SPDX-License-Identifier: Apache-2.0
"""Shared radial kernels. Gradients of heat-smoothed densities and their derivatives."""
from design_multi import *
def radial(z,order,width,kind='moment',lam=.01,n=17,sp=False):
    f,h,c,S,K,scale=z
    m=len(S)
    i=np.arange(n)+(m//2 if sp else 0)
    modes=np.load(root/'gram_full642817.npz')['modes'][i]
    deg=np.where((modes[:,1]==modes[:,2])|(modes[:,2]==0),2,4)
    t=scale[i]/((2*np.pi)**2*width)
    P=np.eye(m)[:,i]
    R=h+lam*(np.diag(np.diag(h))+20/.15*c)
    A,B=np.split(np.eye(2*m),2,axis=1)
    T=np.stack([deg*t**(j+1)*np.exp(-t) for j in range(order)],axis=1)
    if kind=='moment':
        C=c[:m,:m]/4
        X=np.linalg.solve(2*C[np.ix_(i,i)],K[np.ix_(i,i)]/scale[i])
        V=(B@P+A@P@(np.eye(n)-X))@T
    elif kind=='static':V=((B+A*(1-1/S))@P)@T
    elif kind=='free':V=np.column_stack([A@P@T,B@P@T])
    elif kind=='shift':V=B@P@T
    else:raise ValueError
    return -V@np.linalg.solve(V.T@R@V,V.T@f)
def rank(stage):
    z=moments(stage)
    splits=[(moments(stage,[i for i in trainids if i!=s]),moments(stage,[s])) for s in trainids]
    for sp in [False,True]:
        for kind in (['moment','static','free'] if not sp else ['free','shift']):
            for order in [1,2,4]:
                out=[]
                for width in [2,3,4,5,6,8,10,14,20,40]:
                    for lam in [.01,.08]:
                        fn=lambda r:radial(r,order,width,kind,lam,38 if sp else 17,sp)
                        t=fn(z)
                        cv=[loss(b,fn(a))[0] for a,b in splits]
                        out.append([np.mean(cv),width,lam,*loss(z,t),*cv])
                print(stage,'spin' if sp else 'charge',kind,order,np.round(min(out),3))
if __name__=='__main__':rank('full')
