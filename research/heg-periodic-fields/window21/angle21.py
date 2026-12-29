# SPDX-License-Identifier: Apache-2.0
"""Symmetric kinetic control for a change of nodes and a signed cross check."""
import argparse
import time
import resource
import numpy as np
from base21 import bank,Path,N,L,RS,C,K,OUT,TMP,q,sha,compact,read,Parent,eq
from bridge21 import rows,estimate,describe,NAMES,CENTER


EXTRA=('angleA','angleB','angleGain','signedGain','hermiticity','angleCheck','price')
NAMES2=NAMES+EXTRA


def alternate(left,right,g,offset,dg2,k=K):
    raw=rows(left,right,g,offset)
    a,b=raw[:,:,2],raw[:,:,3]
    total=a+b
    assert np.all(total>0)
    p,r=a/total,b/total
    price=k*p*r*dg2
    e,f=left[:,:,3]-CENTER,right[:,:,3]-CENTER
    pooled=p*e+r*f
    correction=(a-b)*price
    signed=raw[:,:,6]*(e-f)
    z=np.stack([a*pooled-correction,b*pooled+correction,signed,total*price],axis=2)
    return np.concatenate([raw,z],axis=2)


def estimators(A,B):
    z=A[...,1]/B[...,0]
    tot=A+z[...,None]*B
    u,v=tot[...,2],tot[...,3]
    a,b=tot[...,10]/u,tot[...,11]/v
    c=tot[...,12]/np.sqrt(u*v)
    prev=estimate(A,B)
    gain=prev[...,2]
    return np.concatenate([prev,np.stack([a+CENTER,b+CENTER,a-b,gain-c,c,gain-a+b,
                                         tot[...,13]/(u+v)],axis=-1)],axis=-1)


def sampled(key,s,c):
    x,y,d=bank(key)
    assert d['cfg']['ids']==s.ids and d['cfg']['phase']==s.key
    own=y[:,:,[5,6,4,1,2]].copy()
    own[:,:,2]*=N
    loc=y[:,:,7:].reshape(-1,N*2)
    pts=x.reshape(-1,N,2)
    cross=[]
    for i in range(0,len(pts),512):
        z,e,t=c.evaluate(pts[i:i+512])
        delta=loc[i:i+512]-z[:,5:]
        cross.append(np.c_[z[:,:2],q(z),e,t,np.einsum('ij,ij->i',delta,delta)])
    z=np.vstack(cross).reshape(*x.shape[:2],6)
    return own,z[:,:,:5],z[:,:,5],d


def test():
    # A periodic scalar Hamiltonian with nonparallel nodal states. Positive
    # guide factors in each law. Independent Rayleigh integrals in weak form.
    x=(np.arange(32768)+.213)*2*np.pi/32768
    v=np.cos(3*x+.1)-.75*np.sin(x)
    k=2.4
    states=[]; truth=[]
    for a,b,t,d in [(1.,.17,.37,.1),(.68,.26,-.5,-.2)]:
        y=a*np.sin(x+t)+b*np.cos(2*x)+d
        u=a*np.cos(x+t)-2*b*np.sin(2*x)
        l=-a*np.sin(x+t)-4*b*np.cos(2*x)
        truth.append((v@y**2+k*(u@u))/(y@y))
        states.append((y,u,l))
    checks=[]
    for g in [(0,0),(1,0),(1,1)]:
        w=[]; laws=[]; gr=[]
        for i,(y,u,l) in enumerate(states):
            T=-k*l/y
            t=u/y
            w.append(np.stack([np.log(abs(y)),np.sign(y),t*t,v+T,T],1)[None])
            gr.append(t)
            laws.append((y*y+g[i]*u*u/C))
        for shift in (-.7,.12,1.2):
            R=alternate(*w,g,shift,(gr[0]-gr[1])[None]**2,k)[0]
            p=estimators(*(law@R/law.sum() for law in laws))
            r=truth[0]-truth[1]
            err=np.max(abs(p[[0,1,2,7,8,9,10,11,12]]-np.r_[truth,r,truth,r,r,0.,0.]))
            assert err<1.e-8
            checks.append(dict(g=g,offset=shift,maxError=err))
    return dict(truth=truth,checks=checks)


def compare(a,b,key1,key2,output):
    start=time.monotonic()
    p,r=Parent(a),Parent(b)
    u,v,dg,d=sampled(key1,p,r)
    y,x,dh,f=sampled(key2,r,p)
    assert not set(d['motion']['chainIDs']).intersection(f['motion']['chainIDs'])
    assert d['cfg']['seed']!=f['cfg']['seed']
    pilot=bank('pilot0')[0][:,1]
    shift=np.median(r.log(pilot)[:,0]-p.log(pilot)[:,0])
    g=[int(c['cfg']['guide']) for c in (d,f)]
    U=alternate(u,v,g,shift,dg)
    V=alternate(x,y,g,shift,dh)
    z=describe(U,V,estimators,NAMES2)
    old=OUT/(output+'.json')
    if old.exists():
        prior=read(old)
        assert prior['sources']==[key1,key2] and prior['banks']==[d['bank'],f['bank']]
        for k in NAMES:
            eq(prior['stats'][k]['value'],z['stats'][k]['value'],2.e-7)
    # Reverse both laws, including the phases and the relative normalization.
    rev=estimators(alternate(y,x,g[::-1],-shift,dh).mean((0,1)),
                   alternate(v,u,g[::-1],-shift,dg).mean((0,1)))
    for k in ('angleGain','signedGain','angleCheck','hermiticity'):
        eq(-rev[NAMES2.index(k)],z['stats'][k]['value'][0],1.e-8)
    z.update(sources=[key1,key2],banks=[d['bank'],f['bank']],ids=[p.ids,r.ids],
             shift=shift,guide=g,code=sha(Path(__file__)),bridge=sha(Path('window21/bridge21.py')),
             seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUT/(output+'angle.json'),z)
    print(output,[(k,z['stats'][k]['value']) for k in ('gain','angleGain','signedGain')],flush=True)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('arg',nargs='*')
    args=ap.parse_args()
    checks=test()
    if args.arg:
        compare(*args.arg)
    else:
        compact(OUT/'toyAngle.json',checks)
        print(checks)
