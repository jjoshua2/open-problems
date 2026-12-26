"""Deterministic joint reference, using the original fast single-copy kernels.
Research use on nonsingular states only. Requires fetch.py and build.sh.
"""
import numpy as np
from sampler import State,load
from joint import REF,STATES
from validate import parse,connected
from analyze import vectors
import time,sys

def positions(tag):
    if tag=='root2':return (0,1,2),np.array([1.,2**.5,1.])
    return STATES[tag],np.ones(len(STATES[tag]))

def amplitude(o,t,ly,alpha,tau):
    a,n=vectors(o)
    v=a@t
    if (v==0).any():raise ArithmeticError('zero sum')
    e=((a*o[...,2])@t)/v
    f=1-alpha*np.tanh((e-REF[ly])*6*ly/tau)
    return n[...,0]+np.log(abs(v))+np.log(f)+1j*np.where(v<0,np.pi,0.)

def make(ly,tag,alpha,tau=1.5):
    assert 0<=alpha<1 and tau>0
    st=State(load(ly))
    offsets,t=positions(tag)
    def logpsi(bits):
        x=np.asarray(bits)
        if x.ndim!=2 or x.shape[1]!=2*st.L or not np.all((x==0)|(x==1)):
            raise ValueError('expected down and up occupations, in that order')
        X=(x[:,st.L:]+2*x[:,:st.L]).astype(np.int8)
        out=[]
        for i in range(0,len(X),64):
            o=np.stack([st.shift(X[i:i+64],b,True) for b in offsets],-2)
            out.append(amplitude(o,t,ly,alpha,tau))
        return np.concatenate(out)
    return logpsi

def check(ly,tag,alpha,tau):
    d=load(ly)
    z=np.load(f'{ly}_933_fresh.npz')
    r=int(z['rows'][0,0])
    X=z['X'][r,0]
    m=z['m'][0,0]
    y,h=connected(X,d)
    assert len(y)==m[0]+1
    target=X.copy()
    target[m[2]]^=np.int8(m[4]);target[m[3]]^=np.int8(m[4])
    i,=np.flatnonzero((y==target).all(-1))
    assert -h[i]==m[1]
    q=make(ly,tag,alpha,tau)
    start=time.process_time()
    v=q(parse(y))
    elapsed=time.process_time()-start
    e=(h@np.exp(v-v[0]))/(6*ly)
    # Independent signed sum on stored components and the single archived edge.
    idx,t=positions(tag)
    ref=np.stack([z['x'][r,0],z['y'][0,0]])[:,idx,:]
    scale=ref[...,0].max(-1)
    a=ref[...,1]*np.exp(ref[...,0]-scale[:,None])*t
    f=1-alpha*np.tanh((((a*ref[...,2]).sum(-1)/a.sum(-1))-REF[ly])*6*ly/tau)
    diff=abs(v[[0,i]].real-scale-np.log(abs(a.sum(-1)*f))).max()
    assert diff<1.e-8 and np.all(np.sign(a.sum(-1))==np.sign(np.cos(v[[0,i]].imag)))
    assert abs(e.imag)<1.e-10
    print(ly,tag,alpha,tau,'rows',len(y),'CPU seconds',elapsed,'parent/edge max log diff',diff,
          'one local energy, not a score',e.real,flush=True)
if __name__=='__main__':
    check(16,'even',.12,1.5)
    check(32,'two',.06,1.5)
