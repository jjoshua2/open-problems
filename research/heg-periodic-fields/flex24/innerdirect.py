# SPDX-License-Identifier: Apache-2.0
"""Direct and gradient-guide follow-up at rs32. Default is point and path tests."""
import argparse
import json
from pathlib import Path
import time
import resource

import numpy as np

from angular import CAP
from bridge import evaluate, shifts, log_gaussian
from crystalguide import Crystal,weights
from gas import Gas
from full import check,transform,LIM
from innerfit import Inner,S
from innergrid import features,RS
from order import geometry
from stats31 import ratio_rows,summarize,combine
from train import OUTPUT,WORK,sha,compact
from umbrella import q,leap
from uncertainty import _motion
from wide import Wide


class Short(Inner):
    def __init__(self,n):
        Wide.__init__(self,n)
        self.original=self.cell.copy()
        self.cell/=S
        self.inv*=S
        self.bg*=S*S


class State:
    def __init__(self,n,p,t):
        key=f'mx{p}{n}r32Refit'
        self.crystal=p=='C'
        self.parent=(Crystal if self.crystal else Gas)(n,t,'polar' if self.crystal else 'gasP',key,rs=RS)
        assert self.parent.tw==t and np.isclose(self.parent.K,5.e5/(n*RS**2))
        (self.a,self.v,self.c),(self.b2,w,self.d),_,h=features(p,n)
        self.b=Short(n)
        self.w=w[None,:]
        np.testing.assert_allclose(self.parent.L,self.a.cell)
        self.models=[sha(Path('day/data',key+'.json')),sha(OUTPUT/f'wide{p}.json'),h]

    def __getattr__(self,k):
        return getattr(self.parent,k)

    def logratio(self,x):
        a=LIM*np.tanh((self.a(x)@self.v.T-self.c)/LIM)
        b=CAP*np.tanh((self.b(x)@self.w.T-self.d)/CAP)
        return (a+b).ravel()

    def fields(self,x,order):
        v=self.a(x,order,self.v)[:,0]
        v[:,0]-=self.c
        a=transform(v,1.,LIM)
        b=self.b.correction(x,self.w,[self.d],order)[0][:,0]
        return a,b

    @staticmethod
    def dress(v,j):
        y=v.copy()
        y[:,0]+=j[:,0]
        y[:,2]+=j[:,1]
        y[:,5:]+=j[:,2:]
        return y

    def ev(self,x,mode=0):
        a,b=self.fields(x,2 if mode else 1)
        return self.dress(self.parent.ev(x,mode),a+b)


def settings(s,n,p,t,rep,guide,smoke):
    assert 0<=rep<=99
    seed=70000000+smoke*1000000+rep*1000+100*(n==128)+10*(p=='C')+2*t+guide
    return dict(seed=seed,shift=seed+200000 if p=='C' else None,guide=bool(guide),
            n=n,phase=p,rs=RS,tw=t,rep=rep,step=.082 if p=='G' else .093,leaps=7,
            chains=12,burn=24 if smoke else 4096,count=32 if smoke else 4096,
            models=s.models,code=sha(Path(__file__)),smoke=smoke)


def paths(s,c):
    p=s.parent
    m,b,h=c['chains'],c['burn'],c['count']
    rng=np.random.Generator(np.random.PCG64DXSM(c['seed']))
    x=p.guarded(rng,m)
    z=p.ev(x)
    def target(x,z):
        return 2*(z[:,0]+s.logratio(x))+(np.log1p(q(z)/(3*s.n)) if c['guide'] else 0.)
    log=target(x,z)
    X=np.empty((m,h,s.n,2))
    acc=np.zeros((2,m))
    rev=0.
    for i in range(-b,h):
        v=rng.normal(size=z[:,5:].shape)
        args=c['step']*rng.uniform(.84,1.16,(m,1)),c['leaps'],3*s.n
        y,u,r=leap(p,x,z,v,*args)
        if i in (-b,0,h//2,h-1):
            xr,_,vr=leap(p,y,u,r,*args)
            rev=max(rev,float(abs(xr-x).max()),float(abs(vr-v).max()))
            assert rev<1.e-6
        for k in (0,1):
            if k==0:
                ratio=.5*((v-r)*(v+r)).sum(1)
            else:
                y=x+rng.normal(size=x.shape)*.048
                u=p.ev(y)
                ratio=0.
            ll=target(y,u)
            lr=ll-log+ratio
            assert not np.any(np.isnan(lr)|np.isposinf(lr))
            hit=np.log(rng.random(m))<lr
            if i>=0:
                acc[k]+=hit
            x[hit],z[hit],log[hit]=y[hit],u[hit],ll[hit]
        if i>=0:
            X[:,i]=x
    expected=2*s.ev(x,1)[:,0]+(np.log1p(q(z)/(3*s.n)) if c['guide'] else 0.)
    check(log,expected,1.e-7)
    return X,dict(reverse=rev,accept=acc/h,attempts=p.attempts)


def stencil(s,x):
    v=s.ev(x,2)
    a,b=s.fields(x,1)
    other=s.b2.first(x,s.w[0])
    other[:,0]-=s.d
    chk=check(b[:,2:],transform(other,1.,CAP)[:,2:])
    d=np.eye(2*s.n).reshape(-1,s.n,2)
    errors=[]
    for h in [.001,.0005]:
        y=x+np.vstack([k*d*h for k in (-2,-1,1,2)])
        z=np.vstack([s.parent.ev(pts) for pts in np.array_split(y,8)])
        r=z[:,1]*v[0,1]*np.exp(z[:,0]+s.logratio(y)-v[0,0])
        l,m,p,t=r.reshape(4,-1)
        g=(l-8*m+8*p-t)/(12*h)
        T=-s.K*(-l+16*m-30+16*p-t).sum()/(12*h*h)
        diff=abs(T-s.kinetic(v)[0])
        assert diff<.02,(h,diff)
        errors.append(dict(h=h,gradient=check(g,v[0,5:],3.e-6),T=diff))
    return dict(stencils=errors,rescale=chk)


def measure(s,c,X):
    pts=X.reshape(-1,s.n,2)
    if s.crystal:
        anchor,shift=shifts(s.parent,len(pts),c['shift'])
    star=geometry(s.n)[1]['Bragg']
    out=[]
    errs=[]
    for j in range(0,len(pts),256):
        sl=slice(j,j+256)
        x=pts[sl]
        base=s.parent.ev(x,2)
        a,b=s.fields(x,2)
        F=q(base)/(3*s.n) if c['guide'] else np.zeros(len(x))
        pin=s.dress(base,a+b)
        args=[]
        if s.crystal:
            mid=x-anchor[sl,None,None]*shift[sl,None,:]/2
            left,right=mid-shift[sl,None,:]/2,mid+shift[sl,None,:]/2
            v,l,r=[s.parent.ev(z,1) for z in (mid,left,right)]
            states=[v,l,r]
            factors=[q(z)/(3*s.n) if c['guide'] else np.zeros(len(x)) for z in states]
            w,raw,_=weights([z[:,0] for z in states],[z[:,1] for z in states],factors,log_gaussian(s,shift[sl]))
            args=[anchor[sl][:2],shift[sl][:2]]
        else:
            l=r=base
            w=1/(1+F)
            raw=np.ones(len(x))
        assert np.all(abs(l[:,1]*r[:,1])==1)
        A,D=s.dress(l,a),s.dress(r,a)
        L,R=s.dress(A,b),s.dress(D,b)
        T=(s.kinetic(L)+s.kinetic(R))/2
        B=T-s.K*np.einsum('ij,ij->i',L[:,5:],R[:,5:])
        e=T+base[:,4]
        old=(s.kinetic(A)+s.kinetic(D))/2+base[:,4]
        price=s.K*(b[:,2:]**2).sum(1)
        bragg=np.mean(abs(np.exp(1j*x@star.T).mean(1))**2,axis=1)
        out.append(np.c_[w,e,T,B,old,b[:,0],price,bragg,1/(1+F),q(pin)/s.n])
        if j==0:
            ref=evaluate(s,x[:2],base[:2,4],*args)
            errs.append(check(np.c_[raw,e,T,B][:2],ref[:,1:5],1.e-6))
    y=np.vstack(out).reshape(*X.shape[:2],10)
    w,e,T,B,old,u,price,bragg,pin,hard=y.transpose(2,0,1)
    v=dict(E=ratio_rows(e,w),T=ratio_rows(T,w),B=ratio_rows(B,w),
           Wide=ratio_rows(old,w*np.exp(-2*u)),priceForm=ratio_rows(old+price,w),
           Bragg=ratio_rows(bragg,w),tail=ratio_rows(hard>30,pin))
    forms={k:{k:1} for k in v}
    forms.update(gain={'Wide':1,'E':-1},check={'E':1,'priceForm':-1})
    return y,dict(**summarize(v,forms),maxPointError=max(errs))


def run(n,p,t,rep,guide,smoke):
    s=State(n,p,t)
    c=settings(s,n,p,t,rep,guide,smoke)
    key='newInner'+str(c['seed'])
    path=OUTPUT/(key+'.json')
    bank=WORK/(key+'.npz')
    if not smoke and path.exists():
        d=json.loads(path.read_bytes())
        assert d['cfg']==c and bank.exists()
        return d
    start=time.monotonic()
    X,info=paths(s,c)
    elapsed=time.monotonic()-start
    test=stencil(s,X[:1,-1]) if smoke else None
    rows,result=measure(s,c,X)
    motion=_motion(X,key)
    out=dict(cfg=c,motion=motion,info=info,tests=test,seconds=time.monotonic()-start,
             sampleSeconds=elapsed,peakKiB=resource.getrusage(0).ru_maxrss,**result)
    if not smoke:
        tmp=bank.with_suffix('.partial')
        with tmp.open('wb') as f:
            np.savez(f,x=X,rows=rows,meta=json.dumps(c))
        tmp.replace(bank)
        compact(path,out)
    print(key,n,p,t,guide,'smoke' if smoke else 'production',out['seconds'],test,flush=True)
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--run',action='store_true')
    ap.add_argument('--size',type=int,choices=[64,128])
    ap.add_argument('--rep',type=int,default=0)
    args=ap.parse_args()
    tests=[]
    for n in ([args.size] if args.size else [64,128]):
        jobs={}
        for g in (0,1):
            for p in 'GC':
                for t in ((0,1) if args.run else (g,)):
                    d=run(n,p,t,args.rep,g,not args.run)
                    jobs[g,p,t]=d
                    if not args.run:
                        tests.append({k:d[k] for k in ('cfg','seconds','peakKiB','info','tests','maxPointError')})
        if args.run:
            ids=sum([d['motion']['chainIDs'] for d in jobs.values()],[])
            assert len(set(ids))==len(ids)
            def arm(p):
                v=[j['stats'] for (_,k,_),j in jobs.items() if k==p]
                return {k:combine([(1/len(v),r[k]) for r in v]) for k in v[0]}
            G,C=arm('G'),arm('C')
            gap={k:combine([(1,G[k]),(-1,C[k])]) for k in G}
            print(n,'gap',gap['E'],'gains',G['gain']['value'],C['gain']['value'],flush=True)
            compact(OUTPUT/f'newInnerPool{n}r{args.rep}.json',dict(G=G,C=C,gap=gap))
    if not args.run:
        compact(OUTPUT/f'innerSmoke{args.size or "All"}.json',tests)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    main()
