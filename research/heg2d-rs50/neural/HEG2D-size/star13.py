# SPDX-License-Identifier: Apache-2.0
"""Shrinking a 26-electron source by periodization, without shortening its physical cutoff."""
from pathlib import Path
import json,sys
import numpy as np
from numba import njit,prange
from scipy.special import j0
from cell26 import geometry
from kernel35 import poly
from size_rule import wave
from size_rule import load_source,cells,hankel,rpa_charge,source
from base import save
root=Path('star')
ref=cells[1]
def read(name):return json.loads((root/(name+'.json')).read_text())
def modes(n,tri,qmax):
    A,R=geometry(tri)[:2]
    lim=int(np.ceil(2*qmax*np.sqrt(n/(4*np.pi))))+6
    m=np.array([(i,j) for i in range(lim) for j in range(-lim,lim+1) if i or j>0])
    g=m@R.T
    q=np.linalg.norm(g,axis=1)*np.sqrt(4*np.pi/n)
    ix=np.argsort(q.round(11),kind='stable')
    m,g,q=m[ix],g[ix],q[ix]
    assert n%2 and q[n//2-1]+1.e-8<q[n//2]
    disk=np.vstack([m[:n//2],-m[:n//2],[0,0]])
    occ=set(map(tuple,disk))
    v=q<qmax
    O=1-np.array([sum(tuple(z) in occ for z in disk+a) for a in m[v]])/n
    return 2*np.pi*g[:n//2],2*np.pi*g[v],q[v],O
def fourier(c,q):
    z,w=np.polynomial.legendre.leggauss(96)
    t=(1+z)/2
    h=np.sqrt(26*np.pi)/2
    return h*h*j0(np.outer(q,h*t))@(w*t*(t-1)**3*np.polynomial.polynomial.polyval(t,c))
def shape(n,tri,r):
    a=load_source(ref)
    h=30*np.sqrt(26*np.pi)/2
    def radial(k,g):
        x=a[k]
        return np.insert(x,1,(3*h*h*x[0]-g)/h**3)*h**np.arange(3,12)
    u,v=radial('u_par',1/3),radial('u_anti',1.)
    c=h/3*poly.coef
    half=.75*u+.25*v-.5*c
    np.testing.assert_allclose(3*half[0]-half[1],h/3)
    eta=.5*(a['eta_par']+a['eta_anti'])*h**np.arange(3,11)
    q0=wave(26)
    ratio=(hankel(ref,q0)+26*np.pad(a['p'],(0,4)))/rpa_charge(source(ref))
    K,G,q,O=modes(n,tri,np.sqrt(4*np.pi*14.5/26))
    native=-.5*(np.sqrt(O**-2+240/q**3)-1/O)
    target=native*np.interp(q,q0,ratio)
    p=(target-fourier(half,q))/n
    t=r/30
    return (np.sqrt(t)*half+(t-np.sqrt(t))*c,eta,np.sqrt(t)*p,K,G)
def config(n,tri,r):
    A,R=geometry(tri)[:2]
    cut=.5*np.sqrt(26/n)
    assert cut<1.1
    images=np.array([(i,j) for i in range(-2,3) for j in range(-2,3) if np.linalg.norm(np.array([i,j])@A)<cut+1.])@A
    return (A,R,images,cut,*shape(n,tri,r))
@njit(cache=True)
def poly0(c,t):
    v=0.
    for i in range(len(c)-1,-1,-1):v=v*t+c[i]
    return v*(t-1)**3
@njit(cache=True)
def logval(x,par):
    A,R,images,cut,u,eta,p,K,G=par
    n=len(x)
    y=x.copy()
    val=0.
    for i in range(n):
        for j in range(i):
            a=x[i,0]-x[j,0]
            b=x[i,1]-x[j,1]
            l=np.rint(b/A[1,1])
            k=np.rint((a-b*A[1,0]/A[1,1])/A[0,0])
            a-=k*A[0,0]+l*A[1,0]
            b-=l*A[1,1]
            for h in range(len(images)):
                dx=a+images[h,0]
                dy=b+images[h,1]
                rr=dx*dx+dy*dy
                if rr>=cut*cut:continue
                t=np.sqrt(rr)/cut
                val+=poly0(u,t)
                e=poly0(eta,t)
                y[i,0]+=dx*e
                y[i,1]+=dy*e
                y[j,0]-=dx*e
                y[j,1]-=dy*e
    for k in range(len(G)):
        co=si=0.
        for i in range(n):
            a=x[i,0]*G[k,0]+x[i,1]*G[k,1]
            co+=np.cos(a)
            si+=np.sin(a)
        val+=p[k]*(si*si+co*co-n)
    M=np.ones((n,n))
    for i in range(n):
        for k in range(n//2):
            a=y[i,0]*K[k,0]+y[i,1]*K[k,1]
            M[i,1+k]=np.cos(a)
            M[i,1+k+n//2]=np.sin(a)
    sign,l=np.linalg.slogdet(M)
    return sign,l+val
@njit(cache=True,parallel=True)
def draw(n,r,params,seed):
    A,R=params[:2]
    data=np.empty((24,80,2*n+2))
    rates=np.zeros((24,2))
    for i in prange(24):
        np.random.seed(seed+i)
        z=np.random.random((n,2))
        if i%2:z=.5+.14*(z-.5)
        x=z@A
        sg,l=logval(x,params)
        step=.009*(26/n)*(50/r)**.25
        accepted=0
        for t in range(4800+80*64):
            y=(((x+np.random.normal(0.,step,(n,2)))@R)%1.)@A
            sn,a=logval(y,params)
            if np.log(np.random.random())<2*(a-l):
                x,sg,l=y,sn,a
                if t<4800:accepted+=1
                else:rates[i,0]+=1
            if t<4800 and t%100==99:
                step*=np.exp(.5*(accepted/100-.4))
                accepted=0
            if t>=4800 and (t+1-4800)%64==0:
                j=(t+1-4800)//64-1
                data[i,j,:2*n]=x.ravel()
                data[i,j,2*n]=sg
                data[i,j,2*n+1]=l
        rates[i,1]=step
    return data,rates/np.array([5120.,1.])
def sample(name,d):
    n,tri,r,seed=[d[k] for k in ('n','tri','r','seed')]
    p=config(n,tri,r)
    data,rates=draw(n,r,p,seed)
    assert np.isfinite(data).all() and rates[:,0].min()>0
    np.savez_compressed(root/(name+'.npz'),data=data,rates=rates,n=n,tri=tri,r=r,seed=seed)
    print(name,rates.mean(0),flush=True)
if __name__=='__main__':
    for name,d in read(sys.argv[1]).items():sample(name,d)
