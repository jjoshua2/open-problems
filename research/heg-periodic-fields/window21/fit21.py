# SPDX-License-Identifier: Apache-2.0
"""Transferred, fitted and sparse angular contractions for the periodic square."""
import time
import resource
import numpy as np
from base21 import N,L,K,RS,OUT,TMP,Path,read,compact,eq,sha,bank
from angular import A2,background
from windowfit import Window
import train
from full import transform
from coupled import err


class Square(Window):
    def __init__(self):
        super().__init__(128,63)
        self.n=N
        self.cell=np.eye(2)*L
        self.inv=np.eye(2)/L
        self.bg=background(N)
        assert 4*np.sqrt(A2)<L

    def subset(self,indices):
        a=Square()
        a.codes=np.ascontiguousarray(self.codes[indices])
        a.labels=[self.labels[i] for i in indices]
        return a


def reference(a,x):
    delta=x[None]-x[:,None]
    y=delta-L*np.rint(delta/L)
    z=(y[:,:,0]+1j*y[:,:,1])/np.sqrt(A2)
    fields=[np.ones(N)]
    for scale in (1,a.s):
        u=np.abs(z/scale)**2
        r=u**2*(np.maximum(0,4-u)/3)**3*np.exp(1-u)
        for m in range(7):
            for p in range(3):
                fields.append((r*(u-1)**p*np.exp(1j*m*np.angle(z))).sum(1)
                              -(scale**2*a.bg[p] if m==0 else 0.))
    index=np.array(fields)
    return np.where(a.codes[:,:,None]<0,index[abs(a.codes)].conj(),
                    index[abs(a.codes)]).prod(1).sum(1).real


def fixed(a):
    first=Path('flex24/data/wideG.json')
    second=Path('range12/data/windowFitG63.json')
    f,s=read(first),read(second)
    assert f['n']==128 and f['rs']==31 and f['cap']==.9 and s['cap']==.65 and s['s']==63
    assert [t.replace('/0 ',' ').removesuffix('/0') for t in a.labels[:597]]==f['labels']
    return {key:dict(w=np.pad(u['w'],(0,len(a.labels)-len(u['w']))),
                        offset=u['offset']*N/128,cap=cap,source=sha(path))
            for key,path,u,cap in [('wide',first,f['wide'],.9),('inner',second,s['fits']['low'],.65)]}


def control(a):
    r=np.random.default_rng(21030028)
    x=bank('pilot0')[0][:4,1].copy()
    p=r.permutation(N)
    x[1]=x[0,p]+r.integers(-2,3,(N,2))*L+3.67
    x[2,1]=x[2,2]
    x[3,1]=x[3,2]+[2*a.s*np.sqrt(A2),0.]
    z=a(x,2)
    w=np.stack([d['w'] for d in fixed(a).values()])
    d=a(x,2,w)
    g=d[:,:,2:].reshape(4,2,N,2)
    checks=dict(reference=err(z[:,:,0],np.stack([reference(a,y) for y in x])),
               values=err(a(x),z[:,:,0]),weighted=err(d,w@z),first=err(d[:,:,2:],a(x,1,w)[:,:,2:]),
               translation=err(g.sum(2),0.),symmetry=err(z[0,:,:2],z[1,:,:2]),
               equivariance=err(g[0][:,p],g[1]),contact=err(g[2,:,1],g[2,:,2]))
    e=np.eye(2*N).reshape(-1,N,2)
    for h in (.001,.0005):
        l,m,u,v=[a(x[0]+j*h*e)@w.T for j in (-2,-1,1,2)]
        grad=(l-8*m+8*u-v).T/(12*h)
        tr=(-l+16*m-30*d[0,:,0]+16*u-v).sum(0)/(12*h*h)
        checks[str(h)]=dict(grad=err(grad,d[0,:,2:],3.e-6),trace=err(tr,d[0,:,1],3.e-5))
    print('control',checks,flush=True)
    return checks


def force(a,key):
    x,y,d=bank(key)
    m,t=x.shape[:2]
    size=len(a.labels)
    totals=[]
    for i in range(m):
        w=y[i,:,0]
        we=w*(y[i,:,1]+32062.)
        f=a(x[i])
        totals.append(np.r_[w.sum(),we.sum(),w@f,we@f])
    totals=np.stack(totals)
    def moments(q):
        r=q/q[...,0,None]
        avg=r[...,2:2+size]
        return avg,r[...,2+size:]-r[...,1,None]*avg
    mean,b=moments(totals.sum(0))
    _,loo=moments(totals.sum(0)-totals)
    print(key,'force complete',flush=True)
    return dict(b=b,avg=mean,diff=(loo-loo.mean(0))*np.sqrt((m-1)/m),bank=d['bank'])


def metric(a,key='parent2'):
    x,y,d=bank(key)
    assert not d['cfg']['guide']
    pts=x[:,32::64].reshape(-1,N,2)
    assert len(pts)==1024 and np.all(y[:,:,0]==1)
    z=[]; gram=0.
    k=len(a.labels)
    for i in range(0,len(pts),32):
        raw=a(pts[i:i+32],1)
        z.append(raw[:,:,0].copy())
        grad=raw[:,:,2:].transpose(0,2,1).copy().reshape(-1,k)
        gram=gram+grad.T@grad
    G=(K/len(pts))*gram
    print('metric complete',flush=True)
    return dict(G=G,D=np.diag(G).copy(),X=np.concatenate(z),w=np.ones(len(pts)),bank=d['bank'])


def subfit(m,F,idx,damp):
    A=np.asarray(idx)
    r=dict(G=m['G'][np.ix_(A,A)],D=m['D'][A],X=m['X'][:,A],w=m['w'])
    b=[[dict(b=f['b'][A],avg=f['avg'][A],diff=f['diff'][:,A])] for f in F]
    save=train.RIDGE,train.SD_MAX
    try:
        train.RIDGE,train.SD_MAX=damp,.1
        t=train.solve([r],b,len(idx))
    finally:
        train.RIDGE,train.SD_MAX=save
    w=np.zeros_like(m['D']); w[A]=t['w']
    return dict(t,w=w,cap=.65)


def greedy(m,F,damp=.03,count=64):
    # Orthogonal forward selection on joint TRAINING force only.
    # Predictions for these supports are selection-biased. Use independent scores.
    d=np.sqrt(m['D'])
    R=m['G']/np.outer(d,d)+damp*np.eye(len(d))
    b=np.mean([f['b'] for f in F],axis=0)/d
    chosen=[]
    for i in range(count):
        gain=b*b/np.maximum(np.diag(R),1.e-8)
        gain[chosen]=0
        j=np.argmax(gain)
        v=R[:,j]/np.sqrt(R[j,j])
        b=b-b[j]/np.sqrt(R[j,j])*v
        R-=np.outer(v,v)
        chosen.append(j)
    return chosen


def train_all():
    start=time.monotonic()
    a=Square()
    checks=control(a)
    fits=fixed(a)
    F=[force(a,'parent'+str(i)) for i in (0,1)]
    m=metric(a)
    # Predict scalar coefficients by the uncapped quadratic approximation.
    # The actual test below uses the exact, separately capped fields.
    w=np.stack([u['w'] for u in fits.values()])
    force2=np.stack([w@f['b'] for f in F])
    price=w@m['G']@w.T
    rate=-np.linalg.solve(price,force2.mean(0))
    print('frozen linear forces, prices, step',force2,price,rate,flush=True)
    order=greedy(m,F)
    for k,idx,d in [('s16',order[:16],.03),('s64',order,.03),('first',range(597),.03),
                    ('short',range(597,1194),.03),('both',range(1194),.03),
                    ('mix',range(2060),.03),('low',range(2060),.003)]:
        z=subfit(m,F,list(idx),d)
        print(k,*[round(z[f],6) for f in ('signal','signalSE','rate','prediction')],flush=True)
        fits[k]=z
    card=dict(checks=checks,models=fits,knots=order,ids=[f['bank'] for f in F+[m]],
              fixed=dict(b=force2,price=price,step=rate),
              code=sha(Path(__file__)),seconds=time.monotonic()-start,
              peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUT/'angfit.json',card)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    train_all()
