# SPDX-License-Identifier: Apache-2.0
"""Turn the verifier's distinct-particle triad slopes into finite-step predictions.

Both normal ordering and amplitudes use the 2.6.2 density conventions. Shell
groups tie all squared-length matches, including inequivalent D4 orbits.
"""
import itertools
import sys
import time
import resource
from types import SimpleNamespace
import numpy as np
from base21 import Path,N,L,K,OUT,Parent,bank,read,sha,eq,enrich,ratio_rows,compact
from fit21 import subfit
from paths import average

# Integer lengths through the upper edge of the sampling window in square_triads.
H=44
TRIADS=['triad_19_17_25_26','triad_23_25_26_29']


class Spectral:
    def __init__(self):
        vectors=[k for k in itertools.product(range(-6,7),repeat=2) if 0<k[0]**2+k[1]**2<=H]
        q2={k:k[0]**2+k[1]**2 for k in vectors}
        idx={k:i for i,k in enumerate(vectors)}
        self.wave=np.array(vectors)*(2*np.pi/L)
        self.sq=np.array([q2[k] for k in vectors])
        self.labels=['pair_'+str(h) for h in sorted(set(q2.values()))]
        self.count=len(self.labels)
        groups={}
        for u,v in itertools.combinations([k for k in vectors if q2[k]>=10],2):
            t=(-u[0]-v[0],-u[1]-v[1])
            if v>=t or q2.get(t,0)<10 or u>=(-t[0],-t[1]):
                continue
            area=abs(u[0]*v[1]-u[1]*v[0])
            if not area:
                continue
            name=(area,*sorted((q2[u],q2[v],q2[t])))
            groups.setdefault(name,[]).append([idx[k] for k in (u,v,t)])
        vec=[]; rows=[]; lam=[2*h for h in sorted(set(q2.values()))]
        for k,entries in sorted(groups.items()):
            rows+=[len(self.labels)]*len(entries)
            vec+=entries
            self.labels.append('triad_'+'_'.join(map(str,k)))
            lam.append(sum(k[1:]))
        self.vec=np.array(vec)
        self.rows=np.array(rows)
        self.lam=np.array(lam)*(2*np.pi/L)**2
        self.pair=np.zeros((len(vectors),self.count))
        for j,k in enumerate(sorted(set(q2.values()))):
            self.pair[:,j]=(self.sq==k)/N/(self.sq==k).sum()
        self.norm=np.bincount(self.rows)
        self.starts=np.r_[0,np.nonzero(np.diff(self.rows))[0]+1]
        self.scale=1/(self.norm[self.count:]*N**1.5)
        self.tied=[self.labels.index(k) for k in TRIADS]

    def features(self,x,order=0,w=None):
        # xp shape [batch,N,2]. Build each exponential from two small signed tables.
        n=len(x)
        axis=np.arange(-6,7)*2*np.pi/L
        table=np.exp((1j*x[:,:,:,None])*axis)
        a,b=np.rint(self.wave.T*L/(2*np.pi)).astype(int)+6
        wave=table[:,:,0,a]*table[:,:,1,b]
        rho=wave.sum(1)
        r=rho[:,self.vec]
        t=r.prod(2).real-(abs(r)**2).sum(2)+2*N
        f=np.column_stack(((abs(rho)**2-N)@self.pair,np.add.reduceat(t,self.starts,axis=1)*self.scale))
        if not order:
            return f if w is None else f@w.T
        if w is None:
            w=np.eye(len(self.labels))
        y=np.empty((n,len(w),2*N+2))
        y[:,:,0]=f@w.T
        # Every distinct-label term is a Laplace eigenfunction. Repeated
        # labels in a raw density product have a different eigenvalue.
        y[:,:,1]=-(f*self.lam)@w.T
        # C[a,i] multiplies i*k_a exp(i*k_a x) for field i, then take real.
        pair=self.pair@w[:,:self.count].T
        c=2*rho.conj()[:,:,None]*pair
        tw=w[:,self.rows].T/(N**1.5*self.norm[self.rows,None])
        for i in range(3):
            d=r[:,:,(i+1)%3]*r[:,:,(i+2)%3]-2*r[:,:,i].conj()
            for j,h in enumerate(self.vec[:,i]):
                c[:,h]+=d[:,j,None]*tw[j]
        for j in (0,1):
            y[:,:,2+j::2]=-(wave@(c*self.wave[:,j,None])).imag.transpose(0,2,1)
        return y


def test(a,index):
    sys.path.insert(0,str(Path(index,'verifier').resolve()))
    from qrec_verify.heg_diagnostics import square_triads,_distinct_three
    model=SimpleNamespace(dim=2,n=N,A=np.eye(2)*L,B=np.eye(2)*(2*np.pi/L))
    triples=square_triads(model,offsets=(-2,-1,0,1,2))
    x=bank('pilot0')[0][:6,1]
    f=a.features(x)
    match={}
    for key,h in triples.items():
        exact=_distinct_three(x,h)
        error=np.max(abs(f[:,a.labels.index(key)]-exact))
        assert error<1.e-10
        match[key]=error
    rng=np.random.default_rng(43567)
    w=rng.normal(0,.02,(3,len(a.labels)))
    dense=a.features(x,2)
    value=a.features(x,2,w)
    eq(value,w@dense,1.e-9)
    perm=rng.permutation(N)
    eq(f,a.features(x[:,perm,::-1]+rng.integers(-2,3,(N,2))*L+2.3),1.e-9)
    h=.0007
    e=np.eye(2*N).reshape(-1,N,2)*h
    l,m,p,q=[a.features(x[0]+z*e) for z in (-2,-1,1,2)]
    g=(l-8*m+8*p-q).T/(12*h)
    t=(-l+16*m-30*f[0]+16*p-q).sum(0)/(12*h*h)
    delta=abs(g-dense[0,:,2:]).max()
    err=abs(t-dense[0,:,1]).max()
    assert delta<1.e-6 and err<.001,(delta,err)
    print('control',len(f[0]),len(a.vec),match,delta,err,flush=True)
    return dict(matches=match,maxGrad=delta,maxLap=err,
                reference=sha(Path(index,'verifier/qrec_verify/heg_diagnostics.py')))


def training(a,k):
    x,y,j=bank('parent'+str(k))
    assert j['cfg']['ids']==Parent().ids
    w,e=y[:,:,:2].transpose(2,0,1)
    z=[]
    for m in range(len(x)):
        f=np.vstack([a.features(xx) for xx in np.split(x[m],8)])
        z.append(np.r_[w[m].sum(),w[m]@(e[m]+32062),w[m]@f,
                       (w[m]*(e[m]+32062))@f,w[m]@(f*f)])
    z=np.array(z)
    def summary(z):
        v=z/z[...,:1]
        avg,ef,f2=np.split(v[...,2:],3,axis=-1)
        return avg,ef-avg*v[...,1,None],np.sqrt(np.maximum(f2-avg*avg,1.e-24))
    avg,b,sd=summary(z.sum(0))
    _,loo,_=summary(z.sum(0)-z)
    print('force',k,2*b[a.tied]/sd[a.tied],flush=True)
    return dict(avg=avg,b=b,sd=sd,diff=(loo-loo.mean(0))*np.sqrt((len(z)-1)/len(z)))


def fit(a):
    F=[training(a,k) for k in (0,1)]
    x,_,j=bank('parent2')
    assert not j['cfg']['guide'] and j['cfg']['ids']==Parent().ids
    pts=x[:,16::32].reshape(-1,N,2)
    fs=[]; G=0.
    for t in np.split(pts,128):
        f=a.features(t,1)
        fs.append(f[:,:,0].copy())
        g=f[:,:,2:].transpose(0,2,1).reshape(-1,len(a.labels))
        G=G+g.T@g
    G*=K/len(pts)
    metric=dict(X=np.vstack(fs),G=G,D=G.diagonal(),w=np.ones(len(pts)))
    results={}
    sets=[('area19',a.tied[:1]),('area23',a.tied[1:]),('pairs',range(a.count)),
          ('polygons',range(a.count,len(a.labels))),('all',range(len(a.labels)))]
    for k,ids in sets:
        z=subfit(metric,F,list(ids),.003)
        results[k]=z
        print(k,'predicted',z['prediction'],flush=True)
    return dict(fits=results,price=np.diag(G),forces=[{k:f[k] for k in ('avg','sd','b')} for f in F])


def score(a,fits,key):
    tick=time.monotonic()
    x,y,d=bank(key)
    w,e=y[:,:,:2].transpose(2,0,1)
    pts=x.reshape(-1,N,2)
    W=np.stack([v['w'] for v in fits.values()])
    off=np.array([v['offset'] for v in fits.values()])
    cap=.65
    values=[]
    for xx in np.split(pts,len(pts)//128):
        u=a.features(xx,1,W)
        v=np.tanh((u[:,:,0]-off)/cap)
        p=K*(1-v*v)**2*np.sum(u[:,:,2:]**2,axis=2)
        values.append(np.stack([cap*v,p]))
    U,P=np.concatenate(values,axis=1).reshape(2,*e.shape,len(W))
    obj=dict(base=ratio_rows(e,w))
    forms=dict(base={'base':1})
    for i,k in enumerate(fits):
        u=U[:,:,i]; p=P[:,:,i]
        obj[k]=ratio_rows(e+p,w*np.exp(2*u))
        forms[k]={'base':1,k:-1}
        obj['cost'+k]=ratio_rows(p,w)
        forms['cost'+k]={'cost'+k:1}
    forms['triples']={'pairs':1,'all':-1}
    sec=time.monotonic()-tick
    s=enrich(obj,forms,sec+d['seconds'])
    print(key,sec,{k:s['stats'][k]['value'] for k in [*fits,'triples']},flush=True)
    return dict(**s,bank=d['bank'],seconds=sec)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    a=Spectral()
    path=OUT/'triadfit.json'
    if sys.argv[1]=='fit':
        start=time.monotonic()
        result=dict(tests=test(a,sys.argv[2]),**fit(a),labels=a.labels,script=sha(Path(__file__)),
                    multiplicities=a.norm[a.count:],seconds=time.monotonic()-start)
        compact(path,result)
    else:
        record=read(path)
        assert record['script']==sha(Path(__file__)) and a.labels==record['labels']
        jobs=[score(a,record['fits'],'parent'+str(i)) for i in (3,4)]
        compact(OUT/'triadscores.json',dict(jobs=jobs,pooled=average(jobs),fit=sha(path),
                peakKiB=resource.getrusage(0).ru_maxrss))
