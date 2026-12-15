# SPDX-License-Identifier: Apache-2.0
"""Impose all seventeen mean powers after the finite transform by a conditional amplitude solve."""
from path_multi import *
from design_multi import solve,moments
def train_slice(row,t,n=3):
    x,u,v,e,w,log=row
    a,p=np.split(t,2)
    sel=np.arange(17)
    assert abs(p).sum()/n<.65 and not a[17:].any()
    for j in range(n):
        f,g,h,d=active_fields(x,v,p/n,sel)
        if j==0:
            F=f[:,:17]
            l0=log
            b=a@g
            du=(u+b)
            R=g[:,:17].transpose(0,2,1)
            L0=v[:,None,:]@R
            delta=-(u*u+2*v*b).sum(1)
            log=log+2*f@a
        x=x+((p/scale/n)@g).reshape(x.shape)
        A=h+np.eye(52)
        sign,l=np.linalg.slogdet(A)
        assert (sign==1).all()
        inv=np.linalg.inv(A)
        R=inv@R
        du=(inv@du[...,None])[...,0]
        v=(A@v[...,None])[...,0]
        log=log+l
        delta-=(inv*d).sum((1,2))
    E=e+1e6*((delta+(du*du).sum(1))/DEN+energy(x)-w)
    Y=active_fields(x,v,np.zeros(M),sel)[0][:,:17]
    lin=(2e6/DEN)*(du[:,None,:]@R-L0)[:,0]
    quad=(1e6/DEN)*(R.transpose(0,2,1)@R)
    return l0,e,F,Y,log,E,lin,quad
def raw(arg):
    s,i=arg
    z=block(data(s),slice(i,i+1200))
    return parts(z,lambda row:train_slice(row,theta),80)
def weights(log):
    w=np.exp(log-log.max())
    return w/w.sum()
def calc(rows,delta):
    l0,e,F,Y,log,E,lin,quad=rows
    w0=weights(l0)
    wt=weights(log+2*F@delta)
    v=quad@delta
    e1=E+(lin+v)@delta
    Eavg=wt@e1
    a=2*(F-wt@F)
    force=lin+2*v
    r=e1-Eavg
    tg=(wt@force)+(wt*r)@a
    cross=(wt*a.T)@force
    H=2*np.einsum('n,nij->ij',wt,quad)+cross+cross.T+((wt*r)*a.T)@a
    return (wt@Y-w0@F,(wt*Y.T)@a,Eavg-w0@e,tg,H,1/(len(wt)*wt.dot(wt)))
def mean(rows,delta):
    return tuple(np.mean(z,0) for z in zip(*(calc(r,delta) for r in rows)))
def fit(rows,objective):
    d=np.zeros(17)
    for j in range(7):
        c,B,v,f,H,ov=mean(rows,d)
        if objective=='match':
            if abs(c).max()<1e-11:break
            d-=np.linalg.solve(B,c)
        else:
            if abs(f).max()<1.e-8:break
            np.linalg.cholesky(H)
            d-=np.linalg.solve(H,f)
    return d
if __name__=='__main__':
    theta=solve(moments(),17,.01,'moment')
    rows=[]
    with ProcessPoolExecutor(6) as pool:
        results=pool.map(raw,[(s,i) for s in trainids for i in range(0,9600,1200)])
        for s in trainids:
            rows.append(tuple(map(np.concatenate,zip(*(next(results) for _ in range(8))))))
    models={}
    for tag in ['linear','match','energy']:
        d=np.zeros(17) if tag=='linear' else fit(rows,tag)
        c,B,v,f,H,ov=mean(rows,d)
        if tag=='match':assert abs(c).max()<1e-10
        if tag=='energy':assert abs(f).max()<1e-7
        print(tag,abs(c).max(),v,ov,np.round(d,4),flush=True)
        t=theta.copy()
        t[:17]+=d
        models[tag]=t
        models['residual_'+tag]=c
    np.savez(root/'match.npz',**models)
