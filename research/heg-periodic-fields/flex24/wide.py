# SPDX-License-Identifier: Apache-2.0
"""Nested angular subspaces including quartic rotational invariants."""
import argparse
import ctypes as ct
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path
import resource
import time
import numpy as np

from angular import Angular, index
from carry import read
from full import LIM, transform, check
from score import candidate
from stats31 import ratio_rows, summarize, combine
from train import OUTPUT, MODELS, compact, force, metric, register, solve, load, sha

SD=.23
NAMES=['density','triad','wide']
PARENTS=['full']+NAMES
GAIN=['gainFull','gainDensity','gainTriad','gainWide','extra','fourth','angle']


def canonical(z):
    return min(tuple(sorted(z)),tuple(sorted((-m,p) for m,p in z)))


@lru_cache(maxsize=1)
def schema4():
    # Enumerate polynomial invariants once, including powers of the same field.
    terms=[]
    ends={}
    fields=[(m,p) for m in range(-6,7) for p in range(3)]
    for d in range(1,5):
        terms.extend(combinations_with_replacement([(0,p) for p in range(3)],d))
    ends['density']=len(terms)
    for d in range(2,5):
        for z in combinations_with_replacement(fields,d):
            if z[0][0]>=0 or sum(m for m,p in z) or (d==4 and sum(p for m,p in z)>1):
                continue
            if z==canonical(z):
                terms.append(z)
        if d>2:
            ends['triad' if d==3 else 'wide']=len(terms)
    lut={z:i for i,z in enumerate(terms)}
    assert len(lut)==len(terms) and ends['density']==34
    ids=[[index(abs(m),p)+22*(m<0) for m,p in z]+[0]*(4-len(z)) for z in terms]
    labels=[' '.join(f'{m}/{p}' for m,p in z) for z in terms]
    return np.ascontiguousarray(ids,dtype=np.int32),labels,ends,lut


class Wide(Angular):
    def __init__(self,n):
        super().__init__(n)
        factors,self.labels,self.end,lut=schema4()
        shared=[]
        for row in self.factors:
            factors3=[((1 if j<2 else -1)*((k-1)//3),(k-1)%3)
                      for j,k in enumerate(row) if k]
            shared.append(lut[canonical(factors3)])
        assert len(set(shared))==151
        self.shared=shared
        self.factors=factors
        fn=ct.CDLL(str(Path('work/flex24/wide.so').resolve())).wide
        fn.argtypes=self.fn.argtypes
        fn.restype=None
        self.fn=fn


def ref(a,x):
    # Full difference tensor and explicit conjugates. Periodize in fractional coordinates.
    f=x@a.inv
    u=f[None,:,:]-f[:,None,:]
    y=(u-np.rint(u))@a.cell
    v=(y[:,:,0]+1j*y[:,:,1])/np.sqrt(2*np.pi/np.sqrt(3))
    u=abs(v)**2
    base=u**2*np.maximum((4-u)/3,0.)**3*np.exp(1-u)
    z=[np.ones(a.n)]
    for m in range(7):
        for p in range(3):
            h=(base*(u-1)**p*np.exp(1j*m*np.angle(v))).sum(1)
            z.append(h-(a.bg[p] if m==0 else 0.))
    z=np.vstack(z)
    return np.prod(np.vstack([z,z.conj()])[a.factors],axis=1).sum(1).real


def controls():
    a=Wide(128)
    print(a.end)
    rng=np.random.Generator(np.random.Philox(64000001))
    b=Angular(128)
    x=load('G',0,0)[0][:4,-1].copy()
    x[1,2]=x[1,3]
    x[2]+=rng.integers(-3,4,size=x[2].shape)@a.cell
    x[3]=x[0,rng.permutation(128)]+rng.normal(size=2)
    v=a(x,2)
    r=dict(dimensions=a.end,shared=check(v[:,a.shared],b(x,2),2.e-8),
           value=check(a(x),v[:,:,0]),reference=check(v[:,:,0],np.array([ref(a,z) for z in x])),
           translation=check(v[:,:,2:].reshape(4,-1,128,2).sum(2),0.,1.e-8),
           coincidence=check(v[1,:,6:8],v[1,:,8:10],1.e-8))
    w=rng.normal(0.,.0005,(3,len(a.labels)))
    row=a(x,2,w)
    r['weighted']=check(row,w@v)
    r['first']=check(a(x,1,w)[:,:,2:],row[:,:,2:])
    # An arbitrary weighted derivative and full Laplacian at an actual Flex point.
    d=np.eye(256).reshape(-1,128,2)
    errors=[]
    for h in (.001,.0005):
        l,m,p,q=[a(x[0]+j*h*d)@w.T for j in (-2,-1,1,2)]
        g=(l-8*m+8*p-q).T/(12*h)
        z=(-l+16*m-30*row[0,:,0]+16*p-q).sum(0)/(12*h*h)
        errors.append(dict(h=h,gradient=check(g,row[0,:,2:],3.e-6),trace=check(z,row[0,:,1],3.e-5)))
    r['fd']=errors
    compact(OUTPUT/'wideControl.json',r)
    print(r)


def fit(p):
    start=time.monotonic()
    a=Wide(128)
    metrics=[metric(p,a,i,t) for i in range(3) for t in (0,1)]
    sec=time.monotonic()-start
    print('metric',p,a.end,sec,flush=True)
    forces=[]
    for i in (3,4):
        forces.append([])
        for t in (0,1):
            forces[-1].append(force(p,a,i,t))
            print('force',p,i,t,time.monotonic()-start,flush=True)
    seen=set()
    jobs=[j['info'] for j in metrics+sum(forces,[])]
    for j in jobs:
        register(j,seen)
    def choose(k):
        old=solve(metrics,forces,k)
        s,c=old['signal'],old['unscaledPrice']
        rate=min(1.,s/c,SD/max(old['unscaledSD'],1.e-15)) if s>0 and c>0 else 0.
        fac=rate/old['rate'] if rate else 0.
        return dict(old,w=old['w']*fac,offset=old['offset']*fac,rate=rate,
                    prediction=2*rate*s-rate**2*c,
                    naivePrediction=fac*(old['naivePrediction']+old['rate']**2*c)-rate**2*c)
    fitted={k:choose(a.end[k]) for k in NAMES}
    card=dict(n=128,rs=31,phase=p,spin='gasP' if p=='G' else 'polar',
              parent='mx'+p+'flex',model=MODELS[p],labels=a.labels,jobs=jobs,sd=SD,cap=LIM,
              **fitted,seconds=time.monotonic()-start,peakKiB=resource.getrusage(0).ru_maxrss,
              kernel=sha(Path('flex24/wide.cpp')),angular=sha(Path('flex24/angular.cpp')),
              program=sha(Path(__file__)),metricSeconds=sec)
    compact(OUTPUT/f'wide{p}.json',card)
    print(p,[fitted[k]['prediction'] for k in NAMES],flush=True)


def models(p,n=128):
    a=Wide(n)
    path=OUTPUT/f'wide{p}.json'
    d=read(path)
    assert d['phase']==p and d['model']==MODELS[p] and d['labels']==a.labels and d['cap']==LIM
    assert d['kernel']==sha(Path('flex24/wide.cpp')) and d['angular']==sha(Path('flex24/angular.cpp'))
    for j in d['jobs']:
        assert j['stats']==sha(Path('motion/data','stats_'+j['key']+'.json'))
    parent=candidate(p,n)
    old=parent[3]['cubic']
    w=np.zeros((4,len(a.labels)))
    w[0,a.shared]=np.array(old['w'])/old['rate']
    w[1:]=[d[k]['w'] for k in NAMES]
    b=np.array([old['offset']/old['rate']]+[d[k]['offset'] for k in NAMES])*n/128
    return a,w,b,d,dict(wide=sha(path),full=parent[-1],code=sha(Path(__file__)))


def increments(pack,x,r):
    a,w,b=pack[:3]
    y=x.reshape(-1,a.n,2)
    result=[]
    for i in range(0,len(y),1024):
        raw=a(y[i:i+1024],1,w)
        val=np.tanh((raw[:,:,0]-b)/LIM)
        price=5.e5/(r*r*a.n)*np.einsum('ijk,ijk->ij',raw[:,:,2:],raw[:,:,2:])*(1-val*val)**2
        result.append(np.stack([LIM*val,price],axis=2))
    return np.concatenate(result).reshape(*x.shape[:2],len(w),2)

def analyze(y,z,seconds,mala):
    w,e,t,b=y[:,:,:4].transpose(2,0,1)
    items={k:ratio_rows(ary,w) for k,ary in zip(['E','T','B'],[e,t,b])}
    for j,k in enumerate(PARENTS):
        v=w*np.exp(2*z[:,:,j,0])
        items[k]=ratio_rows(e+z[:,:,j,1],v)
    items['price']=ratio_rows(z[:,:,-1,1],v)
    items['wideT']=ratio_rows(t+z[:,:,-1,1],v)
    forms={k:{k:1} for k in items}
    forms.update({'gain'+k.capitalize():{'E':1,k:-1} for k in PARENTS})
    forms.update(extra={'full':1,'wide':-1},fourth={'triad':1,'wide':-1},angle={'density':1,'wide':-1})
    out=summarize(items,forms)
    if mala:
        order=np.arange(len(y)).reshape(-1,2,2).transpose(0,2,1).ravel()
        alt=summarize({k:u[order] for k,u in items.items()},forms)
        for k,r in out['stats'].items():
            r['steps']=alt['stats'][k]['start']
    flags=[]
    for k,r in out['stats'].items():
        r['maxBlockSE']=max(r['blocks'].values())
        r['ESSperScoringSecond']=w.size/(seconds*r['tau']) if r['tau']>0 else None
        if k in GAIN+['E','wide']:
            for h in ('start','time','steps'):
                if h in r and abs(r[h][0])>max(1.e-7,3*r[h][1]):
                    flags.append((k,h,r[h]))
            if r['lagLimit']:
                flags.append((k,'lagLimit'))
    for k in ['E']+PARENTS:
        v=out['weights'][k]
        if v['ESS']<.25 or v['maxRelative']>100 or v['sign']<.2:
            flags.append((k,'weight',v['ESS'],v['maxRelative']))
    u=z[:,:,-1,0]
    return dict(out,flags=flags,minmax=[u.min(),u.max()],maxPrice=z[:,:,-1,1].max())


def report(jobs):
    def group(p,ii,tt,law):
        rows=[jobs[p,i,t]['laws'][law if p=='C' else 'E']['stats'] for i in ii for t in tt]
        return {k:combine([(1/len(rows),r[k]) for r in rows]) for k in rows[0]}
    groups={}
    for label,ii in [('all',[5,6,7,8]),('early',[5,6]),('late',[7,8]),('HMC',[6,7]),('MALA',[5,8])]:
        laws=groups[label]={}
        for law in ('E','bounded'):
            out=laws[law]={}
            for part,tt in [('both',[0,1]),('10',[0]),('11',[1])]:
                g,c=[group(p,ii,tt,law) for p in 'GC']
                gap={k:combine([(1,g[k]),(-1,c[k])]) for k in g}
                out[part]=dict(G=g,C=c,gap=gap)
                if part=='both':
                    print(label,law,g['extra']['value'],c['extra']['value'],gap['wide']['value'])
    flags={j['source']['key']+k:v['flags'] for j in jobs.values() for k,v in j['laws'].items() if v['flags']}
    compact(OUTPUT/'wideScore.json',dict(groups=groups,flags=flags,seconds=sum(j['seconds'] for j in jobs.values()),
                                       peakKiB=max(j['peakKiB'] for j in jobs.values())))


def score():
    seen=set()
    jobs={}
    for p in 'GC':
        pack=models(p)
        for j in pack[3]['jobs']:
            register(j,seen)
        for i in range(5,9):
            for t in (0,1):
                start=time.monotonic()
                key=f'mx{p}128r31A{i}1{t}'
                path=OUTPUT/f'w{key}.json'
                base=read(OUTPUT/f'f{key}.json')
                if path.exists():
                    j=read(path)
                    assert j['models']==pack[-1] and j['source']==base['source']
                else:
                    x,y,b,info=load(p,i,t)
                    assert base['source']==info
                    z=increments(pack,x,31)
                    laws={}
                    elapsed=time.monotonic()-start
                    for k,v in [('E',y)]+([('bounded',b)] if p=='C' else []):
                        r=analyze(v,z,elapsed,i in (5,8))
                        for h in ('full','gainFull','E'):
                            np.testing.assert_allclose(r['stats'][h]['value'],base['laws'][k]['stats'][h]['value'],
                                                       atol=3.e-7,rtol=0.)
                        laws[k]=r
                    j=dict(source=info,models=pack[-1],laws=laws,seconds=time.monotonic()-start,
                           peakKiB=resource.getrusage(0).ru_maxrss)
                    compact(path,j)
                jobs[p,i,t]=j
                register(j['source'],seen)
                r=list(j['laws'].values())[-1]
                print(key,j['seconds'],r['stats']['gainWide']['value'],r['stats']['extra']['value'],flush=True)
    report(jobs)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['controls','score','G','C'])
    args=cli.parse_args()
    if args.mode=='controls':
        controls()
    elif args.mode=='score':
        score()
    else:
        fit(args.mode)
