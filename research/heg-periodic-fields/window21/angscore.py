# SPDX-License-Identifier: Apache-2.0
"""Finite-step tests on parent3 and parent4. Keep exact common chain deletions."""
import resource
import time
import numpy as np
from base21 import OUT,N,K,Path,bank,read,sha,compact,enrich,ratio_rows,Parent,settings
from fit21 import Square,fixed
from paths import average


def verify():
    code={f:sha(Path(f)) for f in ['window21/angscore.py','window21/fit21.py',
          'range12/two.cpp','flex24/angular.cpp','range12/windowfit.py','range12/coupled.py',
          'flex24/train.py','work/range12/two.so']}
    s=Parent()
    seen=set()
    for i in range(5):
        d=read(OUT/f'parent{i}.json')
        assert d['cfg']==settings(s,21030100+i,i%2,1024,1024,64)
        ids=d['motion']['chainIDs']
        assert len(set(ids))==64 and seen.isdisjoint(ids)
        seen.update(ids)
    return code


def angular():
    a=Square()
    file=OUT/'angfit.json'
    card=read(file)
    assert card['code']==sha(Path('window21/fit21.py'))
    assert card['ids']==[read(OUT/f'parent{i}.json')['bank'] for i in range(3)]
    for k,d in fixed(a).items():
        assert d['source']==card['models'][k]['source']
    names=list(card['models'])
    assert names[:2]==['wide','inner']
    vals=list(card['models'].values())
    mat,offset,caps=(np.array([d[k] for d in vals]) for k in ('w','offset','cap'))
    return a,names,mat,offset,caps,np.array(card['fixed']['step']),sha(file)


def fields(a,mat,offset,caps,x):
    raw=a(x,1,mat)
    z=np.tanh((raw[:,:,0]-offset)/caps)
    raw[:,:,0]=caps*z
    raw[:,:,2:]*=(1-z*z)[:,:,None]
    return raw


def evaluate(i):
    tick=time.monotonic()
    assert i in (3,4)
    a,names,mat,offset,caps,step,fit=angular()
    x,y,d=bank(f'parent{i}')
    assert d['bank'] not in read(OUT/'angfit.json')['ids']
    w,e=y[:,:,:2].transpose(2,0,1)
    m,t=w.shape
    u=np.empty((m,t,len(names)+2))
    price=np.empty_like(u)
    for j in range(m):
        q=fields(a,mat,offset,caps,x[j])
        comb=np.einsum('bkd,ek->bed',q[:,:2],np.stack([np.ones(2),step]))
        z=np.concatenate([q,comb],axis=1)
        u[j]=z[:,:,0]
        price[j]=K*np.einsum('bkd,bkd->bk',z[:,:,2:],z[:,:,2:])
        if j%16==15:
            print(i,j+1,'chains',round(time.monotonic()-tick,1),flush=True)
    jobs={}
    for j,k in enumerate(names+['unchanged','scalar']):
        U=u[:,:,j]
        P=price[:,:,j]
        # Use centered first-order influence for the covariance. The value is
        # exact at the joint sample mean. The covariance SE is a linearization.
        centered=(U-np.average(U,weights=w))*(e-np.average(e,weights=w))
        obj=dict(parent=ratio_rows(e,w),slope=ratio_rows(-2*centered,w),gradient=ratio_rows(P,w))
        forms={h:{h:1} for h in obj}
        for mult,tag in [(1.,'full'),(.5,'half'),(1.5,'large')]:
            v=w*np.exp(2*mult*U)
            obj[tag]=ratio_rows(e+mult**2*P,v)
            forms[tag]={tag:1}
            forms[tag+'Gain']={'parent':1,tag:-1}
            if mult==1.:
                obj['price']=ratio_rows(P,v)
                forms['price']={'price':1}
        rec=enrich(obj,forms,d['seconds']+time.monotonic()-tick)
        rec.update(U=np.quantile(U,[0,.01,.5,.99,1]),sd=U.std(),maxCost=P.max())
        jobs[k]=rec
        print(k,rec['stats']['fullGain']['value'],flush=True)
    terms={k:ratio_rows(e+price[:,:,j],w*np.exp(2*u[:,:,j]))
           for j,k in enumerate(names+['unchanged','scalar'])}
    contrasts={k+'MinusLow':{k:1,'low':-1} for k in terms if k!='low'}
    paired=enrich(terms,contrasts,d['seconds']+time.monotonic()-tick)
    v=dict(id=d['bank'],fit=fit,jobs=jobs,paired=paired,seconds=time.monotonic()-tick,code=verify(),
           peakKiB=resource.getrusage(0).ru_maxrss)
    compact(OUT/f'ang{i}.json',v)
    return v


def run():
    cards=[]
    code=verify()
    for i in (3,4):
        file=OUT/f'ang{i}.json'
        d=read(file) if file.exists() else evaluate(i)
        assert d['code']==code
        assert d['fit']==sha(OUT/'angfit.json') and d['id']==read(OUT/f'parent{i}.json')['bank']
        cards.append(d)
    results={k:average([d['jobs'][k] for d in cards]) for k in cards[0]['jobs']}
    for k,v in results.items():
        print(k,*[np.round(v[h]['value'],5).tolist() for h in ('slope','gradient','fullGain','halfGain','largeGain')])
    compact(OUT/'angmean.json',results)
    compact(OUT/'angpaired.json',average([d['paired'] for d in cards]))


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    run()
