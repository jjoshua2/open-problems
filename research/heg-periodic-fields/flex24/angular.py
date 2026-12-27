# SPDX-License-Identifier: Apache-2.0
"""Local angular invariants for a bounded smooth log-amplitude correction."""
import ctypes as ct
from itertools import product
from pathlib import Path

import numpy as np

A2=2*np.pi/np.sqrt(3)
CAP=.45
TYPES=('radial','power','cubic')


def index(m,p):
    return 1+3*m+p


def schema():
    # The zero slot is constant. Each feature is Re(Ai Aj conj(Ak)).
    labels, terms, end=[],[],{}
    def add(term):
        labels.append(' '.join(f'{(i-1)//3}/{(i-1)%3}' for i in term if i))
        terms.append(term)
    for p in range(3):
        add((0,0,index(0,p)))
    end['radial']=len(terms)
    for m in range(7):
        for p in range(3):
            for q in range(p,3):
                add((0,index(m,p),index(m,q)))
    end['power']=len(terms)
    for m in range(4):
        for n in range(m,7-m):
            for p,q,r in product(range(2),repeat=3):
                if (not m and q>r) or (m==n and p>q):
                    continue
                add((index(m,p),index(n,q),index(m+n,r)))
    end['cubic']=len(terms)
    assert len(labels)==len(set(labels)) and len(terms)==151
    return labels,np.ascontiguousarray(terms,dtype=np.int32),end


def geometry(n):
    assert n in (64,128)
    lattice=np.array([[1.,0.],[.5,np.sqrt(.75)]])*np.sqrt(A2)
    cell=(np.array([[12,-8],[-2,12]]) if n==128 else 8*np.eye(2)) @ lattice
    inv=np.ascontiguousarray(np.linalg.inv(cell))
    assert np.max(np.linalg.norm(inv,axis=0))*4*np.sqrt(A2) < 1
    np.testing.assert_allclose(np.linalg.det(cell),np.pi*n)
    return cell,inv


def background(n):
    # One uniform neighbour contributes pi*a^2/area times the radial integral.
    x,w=np.polynomial.legendre.leggauss(40)
    u=2*(x+1)
    r=u**2*((4-u)/3)**3*np.exp(1-u)
    return A2*(1-1/n)*np.array([2*np.dot(w,r*(u-1)**p) for p in range(3)])


class Angular:
    def __init__(self,n):
        self.n=n
        self.labels,self.factors,self.end=schema()
        self.cell,self.inv=geometry(n)
        self.bg=background(n)
        self.fn=ct.CDLL(str(Path('work/flex24/angular.so').resolve())).angular
        I,V=ct.c_int,ct.c_void_p
        self.fn.argtypes=[I,I,I,V,I,V,V,V,V,ct.c_double,V,V,I]
        self.fn.restype=None

    def __call__(self,x,order=0,w=None):
        """Order 0 gives every value. At order 1 or 2 return [value,trace,gradient].
        The trace is computed only at order 2. Pass w for linear combinations.
        """
        assert order in (0,1,2)
        x=np.ascontiguousarray(x,dtype=np.float64)
        assert x.ndim==3 and x.shape[1:]==(self.n,2) and np.isfinite(x).all()
        nf=len(self.labels)
        models=nf
        if w is not None:
            w=np.ascontiguousarray(w,dtype=np.float64)
            assert order and w.ndim==2 and w.shape[1]==nf and np.isfinite(w).all()
            models=len(w)
        z=np.empty((len(x),models,2*self.n+2) if order else (len(x),models))
        ptr=lambda a:a.ctypes.data
        self.fn(len(x),self.n,nf,ptr(self.factors),models,None if w is None else ptr(w),
                ptr(x),ptr(self.cell),ptr(self.inv),A2,ptr(self.bg),ptr(z),order)
        assert np.isfinite(z).all()
        return z

    def correction(self,x,w,offset,order=1):
        """Capped value, Laplacian if requested, gradient, and kinetic price / K."""
        z=self(x,order,w)
        v=(z[:,:,0]-np.asarray(offset))/CAP
        a=np.tanh(v)
        s=1-a*a
        norm=np.einsum('ijk,ijk->ij',z[:,:,2:],z[:,:,2:])
        if order==2:
            z[:,:,1]=s*z[:,:,1]-(2/CAP)*s*a*norm
        z[:,:,0]=CAP*a
        z[:,:,2:]*=s[:,:,None]
        return z,norm*s*s


class Dressed:
    """Wrap an existing day evaluator. Preserve its signs, images and kinetic units."""
    def __init__(self,parent,params):
        self.parent=parent
        self.kernel=Angular(parent.n)
        assert params['labels']==self.kernel.labels and params['cap']==CAP
        assert parent.spin==params['spin'] and parent.rs==31
        np.testing.assert_allclose(parent.L,self.kernel.cell)
        self.w=np.array(params['cubic']['w'])[None,:]
        self.offset=params['cubic']['offset']*parent.n/params['n']

    def __getattr__(self,k):
        return getattr(self.parent,k)

    def ev(self,x,mode=0):
        # mode 0 supplies drifts. For all higher modes supply the full log trace.
        x=np.asarray(x).reshape(-1,self.n,2)
        z=self.parent.ev(x,mode)
        j,_=self.kernel.correction(x,self.w,self.offset,2 if mode else 1)
        z[:,0]+=j[:,0,0]
        z[:,2]+=j[:,0,1]
        z[:,5:]+=j[:,0,2:]
        return z

