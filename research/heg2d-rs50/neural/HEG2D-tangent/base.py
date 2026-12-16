# SPDX-License-Identifier: Apache-2.0
"""Shared units and paired diagnostics. Raw arrays from HEG2D-mixed."""
from pathlib import Path
import numpy as np
import json, time
from forecast import dims,targets
from imbalance import k as spin
from equations import stats,weights
from report import blocks,rhat,se,gain
from response import spectral,reciprocal
from generate import features,fields,potential,tau50,energy,mul,dot
from geometry import ids
from state_capped import _g_shells,_closed_shell
from scipy.special import erf
old=Path('../HEG2D-mixed')
development=[targets[3],targets[4],spin,targets[0],targets[1],targets[2]]
def save(path,value):
    Path(path).write_text(json.dumps(value,indent=1,default=lambda x:x.tolist(),allow_nan=False)+'\n')

def raw_data(k,folder='draws'):
    root=old if k in development else Path('.')
    return np.load(root/folder/(k+'.npz'))

def params(k):
    for root in [old,Path('.'),Path('../HEG2D-hierarchy'),Path('../HEG2D-repair'),Path('../HEG2D-response')]:
        p=root/'models'/k/'params.npz'
        if p.exists():return dict(np.load(p))
    raise ValueError(k)

def box(k):
    n,r,_=dims(k)
    return n,r,int(k.split('_')[2]),r*np.sqrt(n*np.pi)

def positions(raw,n):
    return raw[:,2:2+2*n].copy().reshape(-1,n,2),raw[:,2+2*n:].copy()

def contrast(ys,co):
    a=[stats(y) for y in ys]
    est,inf,loo=[sum(x*b[i] for x,b in zip(co,a)) for i in range(3)]
    return [est,max(blocks(inf),(len(loo)-1)*se(loo))]

splits=[np.s_[::2],np.s_[1::2],np.s_[:,:40],np.s_[:,40:]]
def change(y,ref,full=False):
    a,b=stats(y),stats(ref)
    d=dict(gain=gain(a,b),ess=a[3],peak=a[5],ok=bool(a[3]>=.15 and a[5]<=.25))
    if full:
        loo=b[2]-a[2]
        d.update(loo=[loo.min(),loo.max()],rhat=rhat(b[1]-a[1]),
                 splits=[gain(stats(y[s]),stats(ref[s])) for s in splits])
    return d

def aggregate(n,i,j,val):
    # incidence contraction over the pair dimension
    shape=val.shape
    g=np.zeros((shape[0],n,*shape[2:]))
    np.add.at(g,(slice(None),i),val)
    np.add.at(g,(slice(None),j),-val)
    return g.reshape(shape[0],2*n,*shape[3:])

def pair(x,L,up):
    n=x.shape[1]
    i,j=np.triu_indices(n,1)
    same=(i<up)==(j<up)
    angle=np.pi*(x[:,i]-x[:,j])
    R=L/np.pi*np.linalg.norm(np.sin(angle),axis=2)
    direction=(L**2/(2*np.pi))*np.sin(2*angle)/np.maximum(R[:,:,None],1e-25)
    gamma=np.where(same,1/3,1.)
    def radial(f,fp):
        return (gamma*f).sum(1),aggregate(n,i,j,(gamma*fp)[:,:,None]*direction)
    return R,radial

def gauss(x,L,up,width):
    R,radial=pair(x,L,up)
    t=(R/width)**2
    h=np.exp(-t)
    return radial(R*h,(1-2*t)*h)

def radial_j(x,k):
    n,r,up,L=box(k)
    i,j=np.triu_indices(n,1)
    p=params(k)
    same=(i<up)==(j<up)
    v=x[:,i]-x[:,j]
    v-=np.rint(v)
    d=2*np.linalg.norm(v,axis=2)
    z=np.minimum(d-1,0.)
    def coeff(a,g):
        c=L/2
        return np.insert(a,1,(3*c*c*a[0]-g)/c**3)*c**np.arange(3,12)
    a=np.where(same[:,None],coeff(p['u_par'],1/3),coeff(p['u_anti'],1))
    f=np.zeros_like(d)
    g=f.copy()
    for c in a.T[::-1]:
        g=g*d+f
        f=f*d+c
    grad=4*(z**3*g+3*z*z*f)/np.maximum(d,1e-20)
    return (z**3*f).sum(1),aggregate(n,i,j,v*grad[:,:,None])

def modes(x,vec,p):
    t=x@vec.T
    c,s=np.cos(t),np.sin(t)
    C,S=c.sum(1),s.sum(1)
    f=(C*C+S*S-x.shape[1])@p*.5
    g=((c*S[:,None]-s*C[:,None])*p)@vec
    return f,g.reshape(len(x),-1)

def planes(x,k):
    a=params(k)['p']
    gs=_g_shells(1.,len(a))
    return modes(x,np.vstack(gs),np.repeat(a,[len(g) for g in gs]))

def rpa(x,k,cut=4.):
    n,r,up,L=box(k)
    # Half-space Fourier sum, exact noninteracting S0 for these filled shells.
    h=int(np.ceil(cut*L/(r*2*np.pi)))
    v=np.array([(i,j) for i in range(h+1) for j in range(-h,h+1)
                if (i or j>0) and np.hypot(i,j)*2*np.pi*r/L<=cut])
    overlap=np.zeros(len(v))
    for count in (up,n-up):
        if not count:continue
        g=_closed_shell(count,2*np.pi)
        occ=set(map(tuple,np.vstack([g,-g,[0.,0.]]).astype(int)))
        overlap+=np.array([sum((a+i,b+j) in occ for a,b in occ) for i,j in v])
    S0=1-overlap/n
    kabs=2*np.pi*np.linalg.norm(v,axis=1)/L
    z=8*np.pi*(n/L**2)/kabs**3
    # d ln(rs) of -u(k)/area = -(sqrt(S0^-2+z)-1/S0)/(2N).
    return modes(x,2*np.pi*v,-z/(2*n*np.sqrt(S0**-2+z)))
