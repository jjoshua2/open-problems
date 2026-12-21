"""Exact harmonic benchmark. Primitive periodic graph, first neighbors at unit radius."""
import numpy as np
from itertools import product
from pathlib import Path
import json
def lattice(name):
    if name=='tri':P=np.array([[1,0],[.5,np.sqrt(3)/2]])
    if name=='bcc':P=(np.ones((3,3))-2*np.eye(3))/np.sqrt(3)
    if name=='fcc':P=(np.ones((3,3))-np.eye(3))/np.sqrt(2)
    d=len(P);m=5
    shifts=np.array(list(product(range(-2,3),repeat=d)))
    shifts=shifts[np.isclose(np.linalg.norm(shifts@P,axis=1),1.)]
    sites=np.array(list(product(range(m),repeat=d)))
    J=np.ravel_multi_index(((sites[:,None]+shifts)%m).transpose(2,0,1),(m,)*d)
    return shifts@P,J
def closed(d,z,tri):
    A=z/d;B=z-A
    R=(A*(d*B*B+z*(d-1))-3*tri/8)/(2*(d*A*A+z))
    return (1+R/18)/(z-1)
def measure(name):
    p,j=lattice(name);n,z=j.shape;d=p.shape[1]
    tri=int(np.isclose(p@p.T,.5).sum())
    assert tri==dict(tri=12,bcc=0,fcc=48)[name]
    L=np.zeros((n,d,n,d));B=np.zeros_like(L)
    for i in range(n):
        for v,k in zip(p,j[i]):
            U=np.outer(v,v)
            for D,T in [(L,2*U),(B,np.eye(d)-U)]:
                D[i,:,i,:]+=T;D[i,:,k,:]-=T
    L=L.reshape(n*d,n*d);B=B.reshape(n*d,n*d);K=B@B
    rho=(L*K).sum()/(L*L).sum()
    th=closed(d,z,tri)
    assert abs(th-(1+rho/18)/(z-1))<1.e-13
    # Direct nonlinear scalar finite differences, using site transitivity.
    def moments(y):
        b=p+y[:,j]-y[:,:,None,:]
        u=(b*b).sum(-1);w=u**3*np.exp(3-3*u)
        M=w.sum(2);W=(w*w).sum(2);Z=(w**3).sum(2)
        v=b*(w/np.sqrt(u))[:,:,:,None];A=v.sum(2);C=(v*w[:,:,:,None]).sum(2)
        f=M**3-3*M*W+2*Z;g=M*((A*A).sum(-1)-W)-2*(A*C).sum(-1)+2*Z
        return np.stack([f.sum(1),g.sum(1)],1)
    # Only rows on the origin are needed, all sites are equivalent.
    e=np.eye(n*d).reshape(n*d,n,d)
    def fd(h):
        a=[]
        for r in e[:d]:
            a.append((moments(h*(e+r))+moments(-h*(e+r))-moments(h*(e-r))-moments(-h*(e-r)))/(4*h*h))
        q=np.array(a)
        return -(q[:,:,0]*q[:,:,1]).sum()/(q[:,:,0]**2).sum()
    a=fd(.001);b=fd(.0005);estimate=(4*b-a)/3
    assert abs(estimate-th)<1.e-7,(name,estimate,th)
    return dict(d=d,z=z,tri=tri,static=1/(z-1),trace=rho,closed=th,finiteDifference=estimate)
if __name__=='__main__':
    a={k:measure(k) for k in ['tri','bcc','fcc']}
    print(a);Path('shells/data/harmonic.json').write_text(json.dumps(a,indent=1))
