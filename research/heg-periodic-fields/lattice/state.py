"""NumPy reference. Cartesian inputs in rs units, spin blocks up then down.
make(d,rs,order) returns a pinned state by default. grid>1 averages signed
amplitudes over common translations. This slower quadrature is for cross checks.
"""
from pathlib import Path
from itertools import product
import json
import numpy as np
data=Path(__file__).resolve().parent/'data'
def weights(d,r,order='crystal'):
    r=str(float(r)).removesuffix('.0')
    def read(key):return json.loads((data/(key+'.json')).read_text())
    if order in ('zigzag','half','block') and d==2:return np.array(read(order+'64_'+r)[-1]['params'])
    if order!='crystal' or d not in (2,3):raise ValueError('crystal in d=2,3 or zigzag/half/block in d=2')
    if d==3 and r in ('81','82.5','84'):return np.array(read('window'+r)['crystal']['params'])
    if d==2 and r in ('20','25','27'):return np.array(read('lowercrystal64_'+r)[-1]['params'])
    return np.array(read('crystal'+('64' if d==2 else '54')+'_'+r)['steps'][-1]['params'])
def lattice(d,order):
    if d==3:
        a=(8*np.pi/3)**(1/3)*np.eye(3);u=np.array(list(product(range(3),repeat=3)))
        return np.vstack([u,u+.5])@a,3*a,a
    a=(2*np.pi/np.sqrt(3))**.5*np.array([[1,0],[.5,np.sqrt(.75)]])
    u=np.array(list(product(range(8),repeat=2)))
    u=u[np.argsort(u[:,0]%2,kind='stable')]
    L=a.copy();L[0]*=2
    if order=='zigzag':
        u=u[np.argsort((u[:,0]+u[:,1]//2)%2,kind='stable')]
        L[1]=a[0]+2*a[1]
    if order=='half':
        u=u[np.argsort((u[:,0]+(u[:,1]%4==3))%2,kind='stable')]
        L[1]*=4
    if order=='block':
        u=u[np.argsort((u[:,0]+u[:,1]//4)%2,kind='stable')]
        L[1]=a[0]+4*a[1]
    return u@a,8*a,L
def make(d,r,order='crystal',grid=1):
    p=weights(d,r,order);sites,L,U=lattice(d,order)
    n=len(sites);m=n//2;inv=np.linalg.inv(L)
    i,j=np.triu_indices(n,1);s=np.where((i<m)==(j<m),1.,-1.)
    radius=np.array([.85,1.2,1.6,2.15,2.65,3.04,4.1,5.50,7.58])[:(len(p)-1)//2]
    dim=np.broadcast_to(np.array(grid,dtype=int),(d,));assert min(dim)>0
    points=(np.array(list(product(*map(range,dim))))/dim)@U
    def nearest(v):
        f=v@inv;a=np.rint(f);b=f-a
        if d==2:
            x,y=b[...,0],b[...,1];t=(abs(2*x+y)>1)&(abs(x)>=abs(y))
            a[...,0]+=np.where(t,np.sign(x),0.)
            a[...,1]+=np.where((abs(x+2*y)>1)&~t,np.sign(y),0.)
        return v-a@L,a[...,0]
    def single(x):
        x=np.asarray(x,dtype=float).reshape(n,d)
        dist=np.linalg.norm(nearest(x[i]-x[j])[0],axis=1)
        w=dist[:,None]/radius;u=(1+4*w)*np.maximum(0.,1-w)**4
        J=-(r/(d+s)*1.3/6*np.maximum(1-dist/1.3,0.)**6).sum()
        J+=np.sum(u*(p[1:1+len(radius)]+s[:,None]*p[1+len(radius):]))
        terms=[]
        for start in range(0,len(points),32):
            signs=1.;logs=0.
            for a,q in zip(np.split(x,2),np.split(sites,2)):
                v,b=nearest(a[None,:,None,:]+points[start:start+32,None,None,:]-q)
                t=(v*v).sum(-1);z=np.clip((1-4*t/L[0,0]**2)/.36,0,1)
                M=np.exp(-.5*p[0]*t)*z**3*(10-15*z+6*z*z)
                if d==2:M*=1-2*(b%2)
                sg,l=np.linalg.slogdet(M);signs=signs*sg;logs=logs+l
            terms.append(np.stack([signs,logs]))
        signs,logs=np.hstack(terms);top=logs.max()
        if not np.isfinite(top):return 0.,-np.inf
        avg=(signs*np.exp(logs-top)).mean()
        return np.sign(avg),J+top+np.log(abs(avg)) if avg else -np.inf
    return single
