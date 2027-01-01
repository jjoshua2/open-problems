# SPDX-License-Identifier: Apache-2.0
"""Matched target refit with fixed donor coefficients and target-only projection."""
import ctypes as ct
from pathlib import Path
import resource
import time
import numpy as np
from gram import gram
from fit import solve
from mesh33 import mesh,merge
from crossfit import Values
from paths import eq,read,compact,sha
from sample import load,tag
from trial33 import Trial,RESCAP
from share33 import parameters
from full import transform
from train_shape import projection

OUT=Path('map64')
K=5.e5/(64*33**2)
D=95
NMET=48


class Shared64(Trial):
    def __init__(self,p,t):
        super().__init__(64,p,t,'local')
        self.params,h,self.train=parameters(self)
        self.models.append(h['128'])
        a=self.params.mean(0)
        self.W[-1]=a[:-1]
        self.center[-1]=a[-1]
        self.combo=merge(self.parent.basis,mesh(64))
        assert self.K==K and len(self.parent.basis.names)==D

    def delta(self,x,arm):
        # Shared minus source. The two earlier layers are common.
        z=self.basis(x,2,np.ascontiguousarray(self.params[:,:-1]))
        z[:,:,0]-=self.params[:,-1]
        u=transform(z.mean(1),1.,RESCAP)
        return u-transform(z[:,0],1.,RESCAP) if arm=='local' else u


class Tangent(Values):
    def __init__(self,b):
        super().__init__(b)
        self.derive=ct.CDLL('work/map64/direction.so').tangent_rows
        I,V=ct.c_int,ct.c_void_p
        self.derive.argtypes=[I,I,I,V,V,V,I,I,V,V,V,V,V,V]
        self.derive.restype=None
        assert b.q.flags.c_contiguous and b.q.dtype==np.float64

    def both(self,x,g):
        b=self.b
        x=np.ascontiguousarray(x,dtype=float).reshape(-1,b.n,2)
        g=np.ascontiguousarray(g,dtype=float).reshape(x.shape)
        z=np.empty((len(x),2,len(b.names)))
        ptr=lambda a:a.ctypes.data
        self.derive(len(x),b.n,len(b.g),ptr(b.B),ptr(b.g),ptr(self.opp),
                    len(b.names),len(b.term),ptr(b.term),ptr(b.coef),ptr(x),ptr(b.q),ptr(g),ptr(z))
        return z


def source(arm,p,t,j,seen):
    x,y,a=load(arm,64,p,t,j)
    assert a['cfg']['guide']==(j!=2)
    w=y[:,:,0]
    assert (w.sum()-w.sum(1)).min()>0
    eq((w*y[:,:,1]).sum()/w.sum(),a['stats']['E']['value'][0])
    ids=a['motion']['chainIDs']+[i for i in [a['cfg']['seed'],a['cfg']['shift']] if i is not None]
    assert seen.isdisjoint(ids) and len(set(ids))==len(ids)
    seen.update(ids)
    return x,y,dict(name=tag(arm,64,p,t,j),ids=ids,bank=a['bank'],energy=a['stats']['E']['value'])


def metric(s,v,seen):
    x,y,info=source('carry',s.phase,s.tw,2,seen)
    idx=((np.arange(NMET)+.5)*x.shape[1]/NMET).astype(int)
    x=x[:,idx].reshape(-1,64,2)
    a=s.delta(x,'carry')
    w=y[:,idx,0].ravel()*np.exp(2*a[:,0])
    assert w.sum()>0
    z=v.both(x,a[:,2:])
    eq(z[:,0],v(x),1.e-10)
    G=np.zeros((len(v.b.names),)*2)
    A=np.zeros_like(G)
    err=0.
    for i in range(0,len(x),32):
        b=slice(i,i+32)
        g=v.b.ev(x[b])
        r=np.einsum('ijk,ik->ij',g[:,:,2:],a[b,2:])
        err=max(err,abs(g[:,:,0]-z[b,0]).max(),abs(r-z[b,1]).max())
        for sign in [1.,-1.]:
            keep=w[b]*sign>0
            if keep.any():
                h=gram(g[keep,:,2:]*np.sqrt(abs(w[b][keep]))[:,None,None])
                G+=sign*h
                A+=h
    assert err<1.e-8
    info.update(tangent=err,metricCount=len(x),sign=w.sum()/abs(w).sum())
    return K*G/w.sum(),K*A/abs(w).sum(),z[:,0],w,info


def force(s,v,j,center,seen):
    x,y,meta=source('local',s.phase,s.tw,j,seen)
    rows=[]
    for pts,r in zip(x,y):
        a=s.delta(pts,'local')
        O,J=v.both(pts,a[:,2:]).transpose(1,0,2)
        W=r[:,0]*np.exp(2*a[:,0])
        E=r[:,1]+29230.+K*(a[:,2:]**2).sum(1)
        rows.append(np.r_[W.sum(),W@E,W@(O-center),(W*E)@(O-center)+K*W@J])
    rows=np.stack(rows)
    total=rows.sum(0)
    z=np.vstack((total,total-rows))
    assert z[:,0].min()>0
    q=z[:,1:]/z[:,:1]
    mean,weighted=np.split(q[:,1:],2,axis=1)
    f=weighted-q[:,:1]*mean
    meta['shared']=q[0,0]-29230.
    return f,meta


def fit(p,seen):
    tick=time.monotonic()
    states=[Shared64(p,t) for t in [0,1]]
    b=states[0].combo
    v=Tangent(b)
    m=[metric(s,v,seen) for s in states]
    G,A=[np.mean([z[i] for z in m],axis=0) for i in (0,1)]
    Q,proj=projection(A,D)
    base=np.eye(len(A))[:,:D]
    F={}
    sources=[a[-1] for a in m]
    for j in [0,1]:
        for t in [0,1]:
            F[j,t],meta=force(states[t],v,j,m[t][2].mean(0),seen)
            sources.append(meta)
            print(p,j,t,'elapsed',round(time.monotonic()-tick,1),flush=True)
    def solve_for(H):
        f={k:v@H for k,v in F.items()}
        a=[(None,None,r[2]@H,r[3],None) for r in m]
        h=solve(f,H.T@G@H,(H.T@A@H).diagonal(),a,np.ones(H.shape[1],dtype=bool))
        h['w']=H@h['w']
        return h
    core=solve_for(base)
    local=solve_for(Q)
    donor=Path('shape33')/f'shape{p}.json'
    d=read(donor)
    labels=mesh(128).names
    assert d['tag']==mesh(128).tag and len(d['step']['w'])==882+len(labels)
    values=dict(zip(labels,d['step']['w'][882:]))
    target=mesh(64).names
    raw=np.array([values.get(name,0.) for name in target])
    w=Q@raw
    eq(w[D:],raw,1.e-13)
    offsets=[]
    sd=[]
    for _,_,O,a,_ in m:
        r=O@w
        q=abs(a)/abs(a).sum()
        offsets.append(q@r)
        sd.append(np.sqrt(q@(r-q@r)**2))
    transfer=dict(w=w,offset=np.mean(offsets),sd=sd,source=sha(donor),
                  absent=sorted(set(target)-set(labels)),unused=sorted(set(labels)-set(target)))
    print(p,'core',core['cross'],core['quadratic'],'local',local['cross'],local['quadratic'],
          'transfer SD',sd,flush=True)
    compact(OUT/f'fit{p}.json',dict(core=core,local=local,transfer=transfer,phase=p,metric=proj,
            sources=sources,models=states[0].models,tag=mesh(64).tag,metricPerChain=NMET,
            seconds=time.monotonic()-tick,peakKiB=resource.getrusage(0).ru_maxrss))


if __name__=='__main__':
    seen=set()
    for p in 'GC':
        fit(p,seen)
