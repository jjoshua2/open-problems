# SPDX-License-Identifier: Apache-2.0
"""Prediction of Wide savings and a fixed-q order check across the R panel."""
import argparse
import time
import resource
from pathlib import Path
import numpy as np

import carry
from carry import read, key
from order import geometry, frames, ratios, stats
from stats31 import combine
from train import OUTPUT, compact, sha
from wide import analyze, models, increments

H=(2,4,6)
AXES=['E','full','wide']


def vector(job,fields):
    # Return vector estimate with centered jackknife replicate influences.
    x=np.asarray(job['sums'])
    a=np.array([[job['forms'][f].get(k,0.) for k in job['names']] for f in fields])
    def flat(z):
        return (z[...,0]/z[...,1])@a.T
    v=flat(x.sum(0))
    np.testing.assert_allclose(v,[job['stats'][k]['value'][0] for k in fields],rtol=0.,atol=2.e-7)
    leave=flat(x.sum(0)-x)
    return v,(leave-leave.mean(0))*np.sqrt((len(x)-1)/len(x))


def covariance(jobs,fields):
    moments=[vector(u,fields) for u in jobs]
    val=np.mean([x for x,d in moments],axis=0)
    cov=sum(d.T@d for x,d in moments)/len(jobs)**2
    np.testing.assert_allclose(np.sqrt(np.diag(cov)),
        [np.linalg.norm([j['stats'][k]['value'][1] for j in jobs])/len(jobs) for k in fields],
        rtol=0.,atol=2.e-7)
    return val,cov


def freeze():
    frozen={}
    previous=carry.loadall()
    for p in 'GC':
        sources={}
        jobs=[]
        for i in range(5,9):
            for t in [0,1]:
                k=f'wmx{p}128r31A{i}1{t}'
                src=OUTPUT/(k+'.json')
                sources[k]=sha(src)
                j=read(src)
                assert j['models']==models(p)[-1]
                jobs.append(j['laws']['E' if p=='G' else 'bounded'])
        val,cov=covariance(jobs,['gainFull','gainWide'])
        b=val[1]/val[0]
        a=np.array([-b,1.])/val[0]
        se=np.sqrt(a@cov@a)
        forecasts={}
        for n in (64,128):
            for r in range(30,34):
                old=combine([(.25,previous[p,n,r,i,t]['laws']['bounded' if p=='C' else 'E']['stats']['gainFull'])
                            for i in [0,1] for t in [0,1]])['value']
                forecasts[f'{n}/{r}']=[b*old[0],np.hypot(b*old[1],se*old[0])]
        frozen[p]=dict(beta=[b,se],constant=[val[1],np.sqrt(cov[1,1])],calibration=val,
                       covariance=cov,sources=sources,predictions=forecasts)
        print('beta',p,b,se)
    compact(OUTPUT/'widePredicted.json',frozen)


def order(x,w,z):
    n=x.shape[2]
    L,groups,edges,_=geometry(n)
    xx=x[:,::64].reshape(-1,n,2)
    chunks=[frames(xx[j:j+32],L,groups,edges,harmonics=H) for j in range(0,len(xx),32)]
    u={k:np.concatenate([a[k] for a in chunks]).reshape(len(w),-1) for k in chunks[0]}
    ref=frames(xx[:32],L,groups,edges)
    for k,v in ref.items():
        np.testing.assert_array_equal(u[k].ravel()[:32],v)
    names=['minimum','quarter','half','offAxis','Bragg','background','Bragg0','Bragg1','Bragg2']
    names+=[f'{group}{m}' for m in H for group in ('local','global')]
    names+=[f'r{a}_{b}.{what}{m}' for a,b in zip(edges,edges[1:]) for m in H
            for what in ('raw','axis','connected')]
    out={}
    for k,mass in [('original',w[:,::64]),('wide',w[:,::64]*np.exp(2*z[:,::64,-1,0]))]:
        def calc(sl):
            v=mass[sl]
            a=dict(mass=v.sum(1))
            a.update({k:np.sum(v*y[sl],1) for k,y in u.items()})
            return ratios(a,edges,harmonics=H)
        v=calc(slice(None))
        out[k]={j:stats(v[j]) for j in names}
        out[k]['ESS']=mass.mean()**2/(mass*mass).mean()
        if k=='original':
            parent=v
        else:
            out['diff']={j:stats(v[j]-parent[j]) for j in names}
    return out


def config(p,n):
    return dict(frozen=sha(OUTPUT/'widePredicted.json'),fit=models(p,n)[-1],
            code=sha(Path(__file__)),order=sha(Path('grid/order.py')),carry=sha(Path('flex24/carry.py')))


def measure(n,r,i,p,t,prev):
    k=key(p,n,r,i,t)
    path=OUTPUT/('u'+k+'.json')
    code=config(p,n)
    if path.exists():
        old=read(path)
        assert old['config']==code and old['source']==prev['source']
        return
    start=time.monotonic()
    x,_,b,_,provenance=carry.inputs(p,n,r,i,t)
    assert prev['source']==provenance
    base=prev['laws']['E' if p=='G' else 'bounded']
    z=increments(models(p,n),x,r)
    sec=time.monotonic()-start
    a=analyze(b,z,sec,i==2)
    for field in ('E','gainFull','full'):
        np.testing.assert_allclose(a['stats'][field]['value'],base['stats'][field]['value'],
                                   atol=5.e-7,rtol=0.)
    startorder=time.monotonic()
    bond=order(x,b[:,:,0],z)
    end=time.monotonic()
    compact(path,dict(source=provenance,config=code,measure=a,charge=bond,
                      seconds=end-start,orderSeconds=end-startorder,peakKiB=resource.getrusage(0).ru_maxrss))
    print(k,end-start,a['stats']['gainWide']['value'],a['stats']['extra']['value'],flush=True)


def combine_order(arm):
    def join(z):
        return [np.mean([v[0] for v in z]),np.linalg.norm([v[1] for v in z])/len(z)]
    return {k:{f:join([j['charge'][k][f] for j in arm])
            for f in arm[0]['charge'][k] if f!='ESS'} for k in ('original','wide','diff')}


def block(jobs,frozen,n,r,ii,tt):
    fields=AXES+['gainFull','gainWide','extra','fourth','angle']
    result={}
    V=np.zeros((3,3))
    for p in 'GC':
        rows=[jobs[p,n,r,i,t] for i in ii for t in tt]
        arm=[d['measure'] for d in rows]
        val,v=covariance(arm,AXES)
        V+=v
        a={k:combine([(1/len(arm),j['stats'][k]) for j in arm]) for k in fields}
        a['charge']=combine_order(rows)
        if len(ii)==2 and len(tt)==2:
            b,se=frozen[p]['beta']
            uv,cov=covariance(arm,['gainFull','gainWide'])
            coeff=np.array([-b,1.])
            res=coeff@uv
            err=np.sqrt(coeff@cov@coeff+(uv[0]*se)**2)
            const,cerr=frozen[p]['constant']
            np.testing.assert_allclose(uv[1]-res,frozen[p]['predictions'][f'{n}/{r}'][0],atol=5.e-7,rtol=0.)
            a['residual']=dict(relative=[res,err],constant=[uv[1]-const,np.hypot(np.sqrt(cov[1,1]),cerr)])
        result[p]=a
    result['gap']={k:combine([(1,result['G'][k]),(-1,result['C'][k])]) for k in fields}
    result['cov']=V
    return result

def eligible():
    f=read(OUTPUT/'widePredicted.json')
    jobs=carry.loadall()
    for p in 'GC':
        src=f[p]['sources']
        assert len(src)==8
        for k,h in src.items():
            assert sha(OUTPUT/(k+'.json'))==h
    return jobs,f


def pool():
    prev,f=eligible()
    jobs={}
    for idx,ref in prev.items():
        p,n,r,i,t=idx
        path=OUTPUT/('u'+key(*idx)+'.json')
        card=read(path)
        assert card['config']==config(p,n) and card['source']==ref['source']
        jobs[idx]=card
    groups={}
    for n in (64,128):
        grid={}
        for r in range(30,34):
            row=grid[str(r)]={}
            for tag,ii,tt in [('both',[0,1],[0,1]),('R0',[0],[0,1]),('R1',[1],[0,1]),
                              ('10',[0,1],[0]),('11',[0,1],[1])]:
                row[tag]=block(jobs,f,n,r,ii,tt)
            if (n,r)==(64,30):
                row['R2']=block(jobs,f,n,r,[2],[0,1])
            print(n,r,row['both']['gap']['wide']['value'],row['both']['gap']['wide']['maxBlockSE'])
        # Adapt the three state labels of the generic covariance calculation.
        translated={r:{'both':dict(cov=x['both']['cov'],
                    gap={dst:x['both']['gap'][src] for dst,src in zip(carry.STATES,AXES)})}
                    for r,x in grid.items()}
        crossing=carry.cross(translated)
        if 'zero' in crossing:
            c=crossing['cov']
            crossing['wideMinusFull']=[np.diff(crossing['zero'])[1],np.sqrt(c[2,2]+c[1,1]-2*c[2,1])]
        groups[str(n)]=dict(cells=grid,crossing=crossing)
    flags={j['source']['key']:j['measure']['flags'] for j in jobs.values() if j['measure']['flags']}
    compact(OUTPUT/'wideGrid.json',dict(groups=groups,axes=AXES,flags=flags,
            seconds=sum(j['seconds'] for j in jobs.values()),
            orderSeconds=sum(j['orderSeconds'] for j in jobs.values()),
            peakKiB=max(j['peakKiB'] for j in jobs.values())))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Use assertions')
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('mode',choices=['freeze','score','pool'])
    args=cli.parse_args()
    if args.mode=='freeze':
        freeze()
    elif args.mode=='score':
        parents,_=eligible()
        for (p,n,r,i,t),prev in parents.items():
            measure(n,r,i,p,t,prev)
    else:
        pool()
