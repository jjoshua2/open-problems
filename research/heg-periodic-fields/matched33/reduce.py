# SPDX-License-Identifier: Apache-2.0
"""Equal batch and twist contrasts. No numerical pooling across distinct measures."""
import argparse
from pathlib import Path
import json
from itertools import product
import math
import numpy as np
from drift import aggregate,contrast,to_dict,read,write,close,audit,KEYS
from check import OUT,ROOT,key,sha,verify,prior,receipt
FIELDS=['mean','time','start','uniform','ordered','uniformTime','orderedTime']
B=['8','32','128','512','1024','2048']

def mix(items):
    return {name:to_dict(aggregate([(a,d[name]) for a,d in items])) for name in FIELDS}
def svar(items,stat):
    return math.sqrt(sum((a*stat(d))**2 for a,d in items))
def panel(items):
    # Tuples of (coefficient, compact splits, direct card).
    obj=mix([(a,d) for a,d,r in items])
    raw=[(a,r) for a,_,r in items]
    obj['errors']={}
    for k in ('E','B','gain','gainPrice','Bragg','weak0','weak1','reverse','baseline'):
        val=[sum(a*r['stats'][k]['value'][0] for a,r in raw),
             svar(raw,lambda d:d['stats'][k]['value'][1])]
        blocks={b:svar(raw,lambda d:d['stats'][k]['blocks'][b]) for b in B}
        if k in obj['mean']:
            close([*val,blocks['512']],obj['mean'][k][:3])
        obj['errors'][k]=dict(value=val,lagSE=svar(raw,lambda d:d['stats'][k]['lagSE']),
                               blocks=blocks,maxSE=max(blocks.values()))
    return obj

def drift(obj):
    m=np.array(obj['chunks'])
    return {f:contrast(m,f) for f in FIELDS}
def diff(a,b):
    return [a[0]-b[0],math.hypot(a[1],b[1])]
def complete(count):
    ids=prior()
    cards={}
    slices={}
    meta={}
    strata={}
    for j in range(1,count+1):
        d=OUT/f'batch{j}'
        for src,h in receipt(d/'manifest.sha256').items():
            assert sha(Path(src))==h
        verify(j,d,ids)
        meta[j]=read(d/'receipt.json')
        for p,t in product('GC',range(2)):
            k=key(p,t)
            card=read(d/(k+'.json'))
            parts=read(d/(k+'blocks.json'))
            a=(j,p,t)
            cards[a]=card
            slices[a]=drift(parts)
            strata[a]=parts
    results={}
    def terms(group,twist,batch):
        jobs=list(range(1,count+1)) if batch==0 else [batch]
        tw=[0,1] if twist in ('both','diff') else [int(twist)-10]
        phases='GC' if group=='gap' else group
        for j,p,t in product(jobs,phases,tw):
            weight=1/len(jobs)
            weight*=(-1 if group=='gap' and p=='C' else 1)
            weight*=((2*t-1) if twist=='diff' else 1/len(tw))
            yield weight,slices[j,p,t],cards[j,p,t]
    for group,twist in product(('G','C','gap'),('10','11','both','diff')):
        name=group+twist
        z=panel(list(terms(group,twist,0)))
        batches=[mix([(a,m) for a,m,_ in terms(group,twist,j)]) for j in range(1,count+1)]
        z['byBatch']=[{f:{k:v for k,v in d[f].items() if k in ('E','B','T','V','H','Bragg','gain','gainPrice')}
                       for f in ('mean','time','start')} for d in batches]
        z['spread']={}
        if count>1:
            for k in ('E','B','gain','gainPrice','Bragg'):
                vals=np.stack([d['mean'][k] for d in batches])
                z['spread'][k]=dict(meanSE=vals[:,0].std(ddof=1)/np.sqrt(count),
                                    omission=[(vals[:,0].sum()-a)/(count-1) for a in vals[:,0]])
        results[name]=z
    reference=read(ROOT/'data/study.json')['128']['local']['panels']
    for group in 'GC':
        d=results[group+'both']
        d['independentSaving']=diff(reference['all'][group]['E']['value'],d['mean']['E'])
        d['twistChange']=diff(results[group+'diff']['mean']['E'],
                              diff(reference['11'][group]['E']['value'],reference['10'][group]['E']['value']))
        a=d['mean']['gainPrice']
        d['priceGate']=bool(a[0]>max(.01,3*a[1],3*d['errors']['gainPrice']['maxSE']))
    edge=results['gapboth']['mean']['E']
    results['gapboth']['energyGate']=bool(abs(edge[0])>3*max(edge[1],results['gapboth']['errors']['E']['maxSE']))
    old={}
    for t in (0,1):
        k=key('C',t)
        v=read(OUT/(k+'short.json'))
        audit(v,read(ROOT/'data'/(k+'.json')))
        old[t]=drift(v)
    reference={k:mix([(1,old[t])]) for t,k in enumerate(['C10','C11'])}
    reference['Cdiff']=mix([(-1,old[0]),(1,old[1])])
    warnings={}
    for f,k in [('time','T'),('time','V'),('time','B'),('time','H'),('start','Bragg')]:
        cur=results['C11'][f][k]
        before=reference['C11'][f][k]
        short=[]
        for j in range(1,count+1):
            m=np.array(strata[j,'C',1]['chunks'])
            short.append([contrast(v,f)[:,KEYS.index(k)] for v in np.split(m,4,axis=1)])
        warnings[k]=dict(field=f,old=before,current=cur,newMinusOld=diff(cur,before),
                       windows=short,outsideFresh3SE=bool(abs(cur[0]-before[0])>3*max(cur[1],cur[2])),
                       newFlag=bool(abs(cur[0])>3*cur[1]))
    return dict(batches=count,rowsPerCard=32768,columns=['value','chainSE','block512SE','minDelete','maxDelete'],
                labels=KEYS,results=results,short=reference,warnings=warnings)

def show(d):
    for label in ('Gboth','Cboth','gapboth','gap10','gap11','Gdiff','Cdiff'):
        p=d['results'][label]
        m=p['mean']
        print(label,'E',np.round(m['E'][:3],5),'price',np.round(m['gainPrice'][:3],5),
              'raw',np.round(m['gain'][:2],5),'independent',np.round(p.get('independentSaving',[]),4))
    for k,w in d['warnings'].items():
        print('C11',k,np.round(w['current'],7),'new-old',np.round(w['newMinusOld'],7))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--save',action='store_true')
    ap.add_argument('--batches',type=int,choices=(1,2,3),default=3)
    a=ap.parse_args()
    z=complete(a.batches)
    show(z)
    result=OUT/'three.json'
    if a.save:
        assert a.batches==3
        write(result,z)
    elif a.batches==3 and result.exists():
        assert read(result)==json.loads(json.dumps(z,default=lambda x:x.tolist()))
