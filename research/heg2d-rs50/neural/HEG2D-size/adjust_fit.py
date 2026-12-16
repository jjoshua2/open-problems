# SPDX-License-Identifier: Apache-2.0
"""Fit independent blocks after projecting out every previously available direction."""
from adjust_metric import *
groups={'shape':list(range(64,74)),'fields':list(range(74,91)),'hidden':list(range(64))}
def directions(t,blocks=groups,cut=1.e-8):
    K=t['K']
    out={}
    prev=[]
    for label,ids in blocks.items():
        if prev:
            P,_=residual(K,prev,ids,cut)
        else:P=np.eye(n)[:,ids]
        G=P.T@K@P
        norm=np.sqrt(np.diag(K)[ids])
        eig,U=np.linalg.eigh(G/np.outer(norm,norm))
        sel=eig>cut*eig.max()
        out[label]=P@((U[:,sel]/norm[:,None])/np.sqrt(eig[sel]))
        prev+=ids
    return out
def fitblock(t,H):
    k,d,s=predict(t,H)
    v=H@(-.5*d/k)
    gain=(d*d/k).sum()/4
    noise=(s*s/k).sum()/4
    return dict(v=v,gain=gain,noise=noise,rank=len(k))
def old(t):
    data={key:fitblock(t,H) for key,H in directions(t).items()}
    def shrink(c,key):
        a=data[key]
        return a['v']*max(0.,1-c*a['noise']/a['gain'])
    out=dict(base=np.zeros(n),shape=shrink(1.,'shape'))
    for label,c in [('raw',0.),('light',.5),('eb',1.),('strict',1.5)]:
        out[label]=sum(shrink(c,key) for key in data)
    out['field']=out['shape']+shrink(1.,'fields')
    # Ridge comparator in normalized coordinates.
    K=t['K'][:width,:width]
    out['ridge']=np.pad(-.5*np.linalg.solve(K+.1*np.diag(np.diag(K)),t['d'][:width]),(0,n-width))
    return data,out
def local(t,ids,coef=1.):
    R=scan(t)['R'][:,[new.index(i) for i in ids]]
    h=R.T@t['K']@R
    v=-.5*np.linalg.solve(h,R.T@t['d'])
    return R@v*coef
def versions(t):
    data,vals=old(t)
    v=local(t,['flow'])
    b=local(t,['flow','quartic'])
    raw=np.zeros(n)
    raw[92]=v[92]
    return dict(**vals,naked=raw,net=vals['eb']+v,flow=v,dual=b,shape_dual=vals['shape']+b,
                eb_dual=vals['eb']+b,field_dual=vals['field']+b)
def price(t,b):
    return -t['d']@b-b@t['K']@b
