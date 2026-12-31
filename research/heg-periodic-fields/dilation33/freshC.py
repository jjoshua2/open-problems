# SPDX-License-Identifier: Apache-2.0
"""Short independent signed crystal confirmation of the same frozen half-sum."""
from fresh128 import (Shared,Trial,OUT,WORK,read,sha,compact,eq,parameters,config,
                      init,paths,measure,anchors,stat,checks,_motion,derivative,
                      np,time,json,resource,Path,argparse,BITS,TESTS,CODE,combine,
                      deletion,difference,evaluate)
from bridge import shifts

class CrystalHalf(Shared):
    def __init__(self,t):
        Trial.__init__(self,128,'C',t,'local')
        self.params,hashes,self.train=parameters(self)
        self.models.append(hashes['64'])
        self.prior=Trial(128,'C',t,'local')
        mean=self.params.mean(0)
        self.W[-1]=mean[:-1]
        self.center[-1]=mean[-1]
        self.full=np.vstack((self.W,self.prior.W[-1]))
        self.c=np.r_[self.center,self.prior.center[-1]]

def key(t,test=False):
    return 'directC1'+str(t)+('test' if test else '')

def checkpoints(s,X,y,d,c,test):
    a,h=shifts(s.parent,X.shape[0]*X.shape[1],c['shift'])
    ids={(1,X.shape[1]-1)}
    if not test:
        ids.update(tuple(x['index']) for x in d['influence'].values() if x['squareShare']>.1)
    out=[]
    for i,j in sorted(ids):
        k=i*X.shape[1]+j
        x=X[i,j][None]
        row=y[i,j]
        u=x+(np.array([-1,1])[:,None,None]-a[k])*h[k]/2
        v=evaluate(s,x,s.params)
        eq(v[:,3],s.layers(x,1)[-1])
        eq(v[:,1],s.prior.layers(x,1)[-1])
        l,m=s.prior.ev(u,2),s.ev(u,2)
        eq(m[:,0]-l[:,0],row[5])
        eq(s.K*((m[:,5:]-l[:,5:])**2).sum(1),row[6])
        eq(s.kinetic(l).mean(),row[4]-row[1]+row[2])
        eq(s.kinetic(m).mean(),row[2])
        z=dict(index=[i,j],sign=m[:,1],row=row)
        if not test and any((i,j)==tuple(x['index']) and x['squareShare']>.1 for x in d['influence'].values()):
            q=[[derivative(w,b[None])[0] for b in u] for w in (s.prior,s)]
            z['tails']=q
            z['errors']=[[np.mean([v['stencils'][f]['kineticError'][-1] for v in pair]) for pair in q] for f in range(3)]
            z['passed']=bool(max(map(abs,z['errors'][1]))<.03)
        out.append(z)
    return out

def run(t,test):
    start=time.monotonic()
    name=key(t,test)
    s=CrystalHalf(t)
    c=config(s,0,test)
    seed=94400110+t+1000000*test
    c.update(arm='sharedC',seed=seed,shift=seed+300000,chains=8,count=32 if test else 1024)
    c['source'].update({p:sha(Path(p)) for p in CODE+['dilation33/freshC.py']})
    assert s.train.isdisjoint([seed,c['shift']]) and c['guide']
    dest,bank=OUT/(name+'.json'),WORK/(name+'.npz')
    if dest.exists():
        a=read(dest)
        assert a['cfg']==c and (test or sha(bank)==a['bank'])
        return
    assert not bank.exists()
    init(s,c)
    print(name,'start',seed,flush=True)
    X,info=paths(s,c)
    elapsed=time.monotonic()-start
    print(name,'sampled',X.shape,elapsed,flush=True)
    y,prior=measure(s,c,X)
    evaltime=time.monotonic()-start-elapsed
    _,anchor=anchors(s,X,y,c)
    tests=checks(s,X[1:2,-1]) if test else None
    d=stat(y,time.monotonic()-start)
    for k,h in prior['stats'].items():
        eq(d['stats'][{'check':'weak0','Wide':'baseline'}.get(k,k)]['value'],h['value'])
    points=checkpoints(s,X,y,d,c,test)
    motion=_motion(X,name)
    if not test:
        with bank.open('xb') as f:
            np.savez(f,x=X,rows=y,meta=json.dumps(c))
    obj=dict(**d,cfg=c,key=name,bank=None if test else sha(bank),anchor=anchor,tests=tests,
             point=prior['maxPointError'],info=info,motion=motion,points=points,
             sampleSeconds=elapsed,evalSeconds=evaltime,seconds=time.monotonic()-start,
             peakKiB=resource.getrusage(0).ru_maxrss)
    compact(dest,obj)
    print(name,'done',round(obj['seconds'],1),*[d['stats'][k]['value'] for k in ('E','B','gainPrice')],d['flags'],flush=True)

def summary():
    seen=set()
    for path in list(OUT.glob('local*1?r?.json'))+list(OUT.glob('carry*1?r?.json'))+list(OUT.glob('fresh128G*.json')):
        v=read(path)
        seen.update(v['motion']['chainIDs']+[v['cfg']['seed'],v['cfg']['shift']])
    cards=[]
    for test in (True,False):
        for t in BITS:
            d=read(OUT/(key(t,test)+'.json'))
            c=d['cfg']
            assert c['seed']==94400110+t+1000000*test and c['shift']==c['seed']+300000
            assert c['chains']==8 and c['guide'] and c['count']==(32 if test else 1024)
            assert c['burn']==(128 if test else 4096)
            assert all(sha(Path(p))==v for p,v in c['source'].items())
            ids=d['motion']['chainIDs']+[c['seed'],c['shift']]
            assert len(set(ids))==10 and seen.isdisjoint(ids)
            seen.update(ids)
            if not test:
                assert len(d['bank'])==64
                cards.append(d)
    obj={}
    for label,f in [('mean',(.5,.5)),('contrast',(-1.,1.))]:
        obj[label]={}
        for k in TESTS:
            a=combine([(u,d['stats'][k]) for u,d in zip(f,cards)])
            delta=np.concatenate([u*deletion(d,k) for u,d in zip(f,cards)])
            v=a['value'][0]
            a['delete']=dict(range=[v+delta.min(),v+delta.max()],reversals=int(np.count_nonzero((v+delta)*v<0)))
            obj[label][k]=a
    orig=read(OUT/'study.json')['128']['local']['panels']
    obj['rawSaving']=difference(orig['all']['C']['E']['value'],obj['mean']['E']['value'])
    gaps={}
    for t,c in zip(BITS,cards):
        g=read(OUT/('fresh128G1'+str(t)+'.json'))
        gaps[str(10+t)]=combine([(1.,g['stats']['E']),(-1.,c['stats']['E'])])
    gaps['mean']=combine([(.5,gaps['10']),(.5,gaps['11'])])
    obj['gaps']=gaps
    f=OUT/'directC.json'
    print('C and gap',obj['mean']['E']['value'],gaps['mean']['value'],obj['mean']['gainPrice']['value'])
    if f.exists():
        assert read(f)==json.loads(json.dumps(obj))
    else:
        compact(f,obj)

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('stage',choices=('smoke','sample','reduce'))
    a=ap.parse_args()
    if a.stage=='reduce':
        summary()
    else:
        for t in BITS:
            run(t,a.stage=='smoke')
