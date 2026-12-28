# SPDX-License-Identifier: Apache-2.0
"""Transfer unchanged angular coefficients to the R panel. See predict.md."""
import argparse
import json
from pathlib import Path
import time
import resource
import numpy as np

from angular import CAP
from full import LIM
from train import register, OUTPUT, compact, sha
from score import candidate
from direct import settings
from stats31 import combine, ratio_rows, summarize
from uncertainty import _motion

DENSITIES=range(30,34)
STATES=['E','small','full']


def read(path):
    return json.loads(path.read_bytes())


def freeze():
    result={}
    for p in 'GC':
        parts=[]
        sources={}
        for i in range(5,9):
            for t in (0,1):
                key=f'mx{p}128r31A{i}1{t}'
                path=OUTPUT/f'change{key}.json'
                record=read(path)
                sources[key]=sha(path)
                assert record['cfg']['fit']==candidate(p,128)[-1]
                z=record['laws']['E' if p=='G' else 'bounded']
                a=np.asarray(z['sums'])
                def gains(y):
                    u=(y[...,0]/y[...,1]).T
                    b=dict(zip(z['names'],u))
                    return np.array([b['E']-b['cubic'],b['T']-b['shiftedT']])
                val=gains(a.sum(0))
                cov=np.cov(gains(a.sum(0)-a),bias=True)*(len(a)-1)
                np.testing.assert_allclose([val[0],np.sqrt(cov[0,0])],z['stats']['gaincubic']['value'],
                                           atol=2.e-8,rtol=0.)
                parts.append((val,cov))
        mu=sum(v[0] for v in parts)/len(parts)
        cov=sum(v[1] for v in parts)/len(parts)**2
        def project(b):
            return [b@mu,np.sqrt(b@cov@b)]
        table={}
        for r in DENSITIES:
            a=31/r
            table[str(r)]=dict(fixed=project(np.array([a,a*(a-1)])),flat=project(np.array([1.,0.])))
        result[p]=dict(basis=['gain','gainT'],mean=mu,cov=cov,predictions=table,sources=sources)
        print('forecast',p,mu,table)
    compact(OUTPUT/'predicted.json',result)


def key(p,n,r,i,t):
    return f'mx{p}{n}r{r}R{i}1{t}'


def inputs(p,n,r,i,t):
    k=key(p,n,r,i,t)
    mc,stat,day=Path('motion/data',k+'.json'),Path('motion/data','stats_'+k+'.json'),Path('day/data',k+'.json')
    d,old,meta=map(read,(mc,stat,day))
    model=f'mx{p}{n}r{r}Refit'
    expect=settings(p,n,r,f'R{i}',t,model,8192)
    digest=sha(Path('day/data',model+'.json'))
    assert d['status']=='complete' and d['cfg']==dict(expect,sha=digest)
    assert old['modelSHA256']==digest and old['model']==meta['fit']==model
    assert meta['valid'] and (meta['n'],meta['tw'],meta['rs'])==(n,t,r)
    assert old['streams']==[expect['seed']+v for v in ((0,5000000,7100000) if p=='C' else (0,))]
    assert bool(meta.get('mala'))==(i==2)
    with np.load(Path('work/day',k+'.npz'),allow_pickle=False) as bank:
        x,y=bank['x'],bank['rows']
    assert x.shape==(12,8192,n,2) and y.shape==(12,8192,8)
    assert x.dtype==y.dtype==np.float64 and _motion(x,k)==old['motion']
    bound=y
    provenance=dict(key=k,model=digest,manifest=sha(mc),stats=sha(stat),day=sha(day),
                    ids=old['motion']['chainIDs'],streams=old['streams'])
    if p=='C':
        ab=Path('grid/data','shift'+k+'.json')
        assert read(ab)['seed']==old['streams'][-1]
        provenance.update(shift=sha(ab))
        with np.load(Path('work/grid','shift'+k+'.npz'),allow_pickle=False) as bank:
            bound=bank['rows']
        np.testing.assert_array_equal(y[:,:,4:],bound[:,:,4:])
        assert abs(bound[:,:,0]).max()<1/.35+1.e-8
    return x,y,bound,old,provenance


def terms(x,pack,r):
    # Simultaneously score both steps. The bare gradient is computed only once.
    a,w,b,d,_=pack
    cost=5.e5/(a.n*r*r)
    rate=d['cubic']['rate']
    assert 0.<rate<=1.
    x=x.reshape(-1,a.n,2)
    rows=[]
    for i in range(0,len(x),1024):
        y=a(x[i:i+1024],1,w[-1:])[:,0]
        v=y[:,0]-b[-1]
        norm=cost*(y[:,2:]**2).sum(1)
        u=np.tanh(v/CAP)
        z=np.tanh(v/(rate*LIM))
        rows.append(np.c_[CAP*u,norm*(1-u*u)**2,LIM*z,norm*((1-z*z)/rate)**2])
    return np.concatenate(rows).reshape(12,8192,4)


def analyze(y,z,old,label,seconds,mala):
    w,e,t,b=y[:,:,:4].transpose(2,0,1)
    u,du,v,dv=z.transpose(2,0,1)
    parts={'E':ratio_rows(e,w),'T':ratio_rows(t,w),'B':ratio_rows(b,w)}
    for k,j,price in [('small',u,du),('full',v,dv)]:
        l=w*np.exp(2*j)
        parts[k]=ratio_rows(e+price,l)
        parts[k+'T']=ratio_rows(t+price,l)
        parts[k+'Price']=ratio_rows(price,l)
    forms={k:{k:1} for k in parts}
    forms.update(gainSmall={'E':1,'small':-1},gainFull={'E':1,'full':-1},extra={'small':1,'full':-1})
    report=summarize(parts,forms)
    np.testing.assert_allclose(report['stats']['E']['value'],old['stats'][label]['value'],
                               atol=2.e-7,rtol=0.)
    if mala:
        order=np.arange(len(y)).reshape(-1,2,2).transpose(0,2,1).ravel()
        alt=summarize({k:v[order] for k,v in parts.items()},forms)
        for k,s in report['stats'].items():
            s['steps']=alt['stats'][k]['start']
    flags=[]
    for k,s in report['stats'].items():
        s['maxBlockSE']=max(s['blocks'].values())
        s['ESSperScoringSecond']=w.size/(seconds*s['tau']) if s['tau']>0 else None
        if k in ('E','small','full','gainFull','gainSmall','extra'):
            for field in ('start','time','steps'):
                if field in s and abs(s[field][0])>max(1.e-7,3*s[field][1]):
                    flags.append((k,field,*s[field]))
            if s['lagLimit']:
                flags.append((k,'lagLimit'))
    for k in STATES:
        a=report['weights'][k]
        if a['ESS']<.25 or a['sign']<.2 or a['maxRelative']>100:
            flags.append((k,'weight',a['ESS'],a['maxRelative']))
    report.update(flags=flags,ratio=[np.exp(2*v.min()),np.exp(2*v.max())],maxPrice=dv.max())
    return report


def checked_forecast():
    path=OUTPUT/'predicted.json'
    for p,d in read(path).items():
        expect={f'mx{p}128r31A{i}1{t}' for i in (5,6,7,8) for t in (0,1)}
        assert set(d['sources'])==expect
        for k,h in d['sources'].items():
            a=OUTPUT/f'change{k}.json'
            assert sha(a)==h and read(a)['cfg']['fit']==sha(OUTPUT/f'angular{p}.json')
    return sha(path)


def codeid(p):
    return dict(fit=sha(OUTPUT/f'angular{p}.json'),script=sha(Path(__file__)),forecast=checked_forecast(),
                kernel=sha(Path('flex24/angular.cpp')),wrapper=sha(Path('flex24/angular.py')))


def verify(d,p,n,r,i,t):
    k=key(p,n,r,i,t)
    c=d['source']
    assert d['implementation']==codeid(p) and c['key']==k
    assert c['manifest']==sha(Path('motion/data',k+'.json'))
    assert c['day']==sha(Path('day/data',k+'.json'))
    assert c['model']==sha(Path('day/data',f'mx{p}{n}r{r}Refit.json'))
    if p=='C':
        assert c['shift']==sha(Path('grid/data','shift'+k+'.json'))
    stat=Path('motion/data','stats_'+k+'.json')
    a=read(stat)
    assert c['stats']==sha(stat) and c['streams']==a['streams']
    assert c['ids']==a['motion']['chainIDs'] and c['model']==a['modelSHA256']


def score(n,r,i):
    for p in 'GC':
        pack=candidate(p,n)
        for t in [0,1]:
            path=OUTPUT/('r'+key(p,n,r,i,t)+'.json')
            code=codeid(p)
            assert code['fit']==pack[-1]
            if path.exists():
                verify(read(path),p,n,r,i,t)
                continue
            start=time.monotonic()
            x,y,b,old,provenance=inputs(p,n,r,i,t)
            z=terms(x,pack,r)
            duration=time.monotonic()-start
            a=analyze(y,z,old,'E',duration,i==2)
            laws={'E':a}
            if p=='C':
                laws['bounded']=analyze(b,z,old,'bounded',duration,i==2)
                a=laws['bounded']
            seconds=time.monotonic()-start
            record=dict(source=provenance,implementation=code,laws=laws,seconds=seconds,
                        peakKiB=resource.getrusage(0).ru_maxrss)
            compact(path,record)
            print(path.name,seconds,*[a['stats'][k]['value'] for k in ('gainSmall','gainFull')],flush=True)

def loadall():
    seen=set()
    cards={}
    checked_forecast()
    for p in 'GC':
        for j in candidate(p,128)[3]['jobs']:
            register(j,seen)
        for i in range(5,9):
            for t in (0,1):
                register(read(OUTPUT/f'changemx{p}128r31A{i}1{t}.json')['cfg']['source'],seen)
    for n in (64,128):
        for r in DENSITIES:
            for i in range(3 if (n,r)==(64,30) else 2):
                for p in 'GC':
                    for t in [0,1]:
                        k=key(p,n,r,i,t)
                        d=read(OUTPUT/('r'+k+'.json'))
                        c=d['source']
                        verify(d,p,n,r,i,t)
                        register(c,seen)
                        cards[p,n,r,i,t]=d
    return cards


def block(cards,n,r,law,ii,tt,fields):
    d={}
    cov=np.zeros((3,3))
    def arm(p):
        nonlocal cov
        jobs=[cards[p,n,r,i,t]['laws'][law if p=='C' else 'E'] for i in ii for t in tt]
        for j in jobs:
            x=np.array(j['sums'])[:,[j['names'].index(k) for k in STATES]]
            z=x.sum(0)-x
            leave=z[:,:,0]/z[:,:,1]
            cov+=(len(x)-1)*np.cov(leave.T,bias=True)/len(jobs)**2
        return {k:combine([(1/len(jobs),j['stats'][k]) for j in jobs]) for k in fields}
    g,c=arm('G'),arm('C')
    delta={k:combine([(1,g[k]),(-1,c[k])]) for k in fields}
    np.testing.assert_allclose(np.sqrt(np.diag(cov)),[delta[k]['value'][1] for k in STATES],
                               rtol=0.,atol=1.e-7)
    return dict(G=g,C=c,gap=delta,cov=cov)


def cross(grid):
    a,b=grid['30']['both'],grid['33']['both']
    def col(d):
        return np.array([d['gap'][k]['value'][0] for k in STATES])
    y=30**2*col(a)
    z=33**2*col(b)
    va=30**4*a['cov']
    vb=33**4*b['cov']
    table={}
    for r in (31,32):
        target=grid[str(r)]['both']
        lam=(r-30)/3
        pred=((1-lam)*y+lam*z)/r**2
        pv=((1-lam)**2*va+lam**2*vb)/r**4
        table[str(r)]=dict(prediction=pred,cov=pv,residual=col(target)-pred,residualCov=pv+target['cov'])
    if np.any((y>=0)|(z<=0)):
        return dict(tests=table,warning='not all three curves bracket zero')
    values=30-3*y/(z-y)
    u=-3*z/(z-y)**2
    v=3*y/(z-y)**2
    cov=va*np.outer(u,u)+vb*np.outer(v,v)
    m=np.eye(3)-np.eye(3)[0]
    return dict(tests=table,zero=values,zeroSE=np.sqrt(np.diag(cov)),cov=cov,
                shift=m@values,shiftSE=np.sqrt(np.maximum(0.,np.diag(m@cov@m.T))),
                weakEndpoint=bool(np.any((y**2<4*np.diag(va))|(z**2<4*np.diag(vb)))))


def compactpool():
    cards=loadall()
    frozen=read(OUTPUT/'predicted.json')
    groups={}
    fields=STATES+['gainSmall','gainFull','extra']
    for law in ('bounded','E'):
        out=groups[law]={}
        for n in (64,128):
            grid={}
            for r in DENSITIES:
                results=grid[str(r)]={}
                for tag,ii,tt in [('both',[0,1],[0,1]),('R0',[0],[0,1]),('R1',[1],[0,1]),
                                  ('10',[0,1],[0]),('11',[0,1],[1])]:
                    results[tag]=block(cards,n,r,law,ii,tt,fields)
                if (n,r)==(64,30):
                    results['R2']=block(cards,n,r,law,[2],[0,1],fields)
                z=results['both']
                for p in 'GC':
                    val,se=z[p]['gainSmall']['value']
                    pred=frozen[p]['predictions'][str(r)]
                    results[p+'errors']={k:[val-v,np.hypot(se,e)] for k,(v,e) in pred.items()}
                    def passed(tag,field):
                        s=results[tag][p][field]
                        return bool(s['value'][0]>3*max(s['value'][1],s['maxBlockSE']))
                    results[p+'passed']={k:all(passed(tag,k) for tag in ('R0','R1'))
                                         for k in ('gainSmall','gainFull','extra')}
                print(n,r,law,*[z[p]['gainFull']['value'] for p in 'GC'],z['gap']['full']['value'])
            out[str(n)]=dict(cells=grid,crossing=cross(grid))
    flags={d['source']['key']+law:a['flags'] for d in cards.values()
           for law,a in d['laws'].items() if a['flags']}
    compact(OUTPUT/'carried.json',dict(order=STATES,flags=flags,groups=groups,
            seconds=sum(d['seconds'] for d in cards.values()),peakKiB=max(d['peakKiB'] for d in cards.values())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['freeze','score','pool'])
    args=cli.parse_args()
    if args.mode=='freeze':
        freeze()
    elif args.mode=='score':
        for n in (64,128):
            for r in (30,33,31,32):
                for i in range(3 if (n,r)==(64,30) else 2):
                    score(n,r,i)
    else:
        compactpool()
