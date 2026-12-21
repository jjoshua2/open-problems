"""Blind 3D rs=60 interpolation of the two fitted 54-electron amplitudes and a spin tangent."""
from fluid import *
from math import comb
from stationary import estimate
import state54
def dim(raw,r):
    a=raw.copy()
    a[:16]*=float(r)**np.tile(np.r_[3,5:12],2)
    a[16:32]*=float(r)**np.tile(np.arange(3,11),2)
    a[40]/=r
    return a
def restore(b,r):
    a=b.copy()
    a[:16]/=float(r)**np.tile(np.r_[3,5:12],2)
    a[16:32]/=float(r)**np.tile(np.arange(3,11),2)
    a[40]*=r
    return a
def interp(r):
    lo=dim(state54.weights(30,'amplitude'),30)
    hi=dim(state54.weights(90,'amplitude'),90)
    f=(np.sqrt(r)-np.sqrt(30))/(np.sqrt(90)-np.sqrt(30))
    return (1-f)*lo+f*hi
def tangent(r):
    lo=dim(state54.weights(30,'amplitude'),30);hi=dim(state54.weights(90,'amplitude'),90)
    a=(hi-lo)/(2*np.sqrt(r)*(np.sqrt(90)-np.sqrt(30)))
    d=np.zeros_like(a)
    u=(a[:8]-a[8:16])*.5
    # x/8 (1-x/c)^10 exactly cancels the spin cusp of the derivative.
    c=lo[40]
    u[1:]-=np.array([comb(7,j)*(-1/c)**j for j in range(1,8)])/(8*c**3)
    d[:8]=u;d[8:16]=-u;d[54:67]=a[54:67]
    return d
def evaluate(x,n,r,p,s):
    a=call(p,n,r,x)
    b=call(s,n,r,x)
    assert np.all(a[:,1]==b[:,1])
    return b[:,0]-a[:,0],b[:,6:]-a[:,6:]
def main():
    n=54;r=60;seed=29500060
    p0=start(n,r);p1=restore(interp(r),r);dq=restore(interp(r)+tangent(r),r)
    res={}
    for j,p in enumerate([p0,p1]):
        y=draw(p,n,r,seed+100*j,(16,704),2200)
        E=y[:,:,5];a=stats(y)
        print('direct',j,a,flush=True)
        if j==1:
            x=np.ascontiguousarray(y[:,:,7:].reshape(-1,3*n));f,g=evaluate(x,n,r,p1,dq)
            Q=5e5/n/r**2*np.sum(g*g,1)
            v=estimate(E,f.reshape(E.shape),Q.reshape(E.shape),r=20)
            del v['linear'],v['bounded']
            a.update(test=v,params=p.tolist(),increment=(dq-p1).tolist())
            print('spin',v['newton'],v['score'],flush=True)
        res[['naive','transferred'][j]]=a
    (dest/'midpoint.json').write_text(json.dumps(res,indent=1))
if __name__=='__main__':main()
