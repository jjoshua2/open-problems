# SPDX-License-Identifier: Apache-2.0
"""Verify complete trajectories at import and reproduce signed contrasts from compact sums."""
from pathlib import Path
import json,sys,re,argparse,shutil,tempfile
import numpy as np
sys.path.insert(0,'matched33')
from check import receipt,sha,keep,key,read,prior,verify,write,OUT
from drift import close,audit,KEYS,rows
from reduce import panel,drift,diff
from tables import pair,names,table

HERE=Path('long33')
PIN="a8d430d7f40a29e14815ce643b57479c8fa326ab"
COMBOS=[('C',1),('G',1),('C',0),('G',0)]
def prior_ids():
    seen=prior()
    for j in range(1,4):
        verify(j,OUT/f'batch{j}',seen)
    return seen

def inspect(j,d,seen):
    meta=read(d/'timing.json')
    assert meta['pin']==PIN and 'Exit status: 0' in meta['timing']
    for file in ('test','sample'):
        for f,h in receipt(d/(file+'.sha256')).items():
            assert sha(d/Path(f).name)==h
    for src,h in receipt(d/'inputs.sha256').items():
        assert sha(Path(src))==h
    binary=receipt(d/'build.sha256')
    current={}
    for test in (True,False):
        for p,t in COMBOS:
            k=key(p,t)+('test' if test else '')
            r=read(d/(k+'.json'))
            c=r['cfg']
            old=read(OUT/'batch1'/(k+'.json'))['cfg']
            keep(r,seen)
            assert c['step']==(.078 if p=='C' else .068) and c['leaps']==11 and c['rep']==j
            assert (c['count'],c['burn'])==(((256,2048) if p=='C' else (32,128)) if test else (8192,8192))
            assert c['seed']==94680000+100*j+10*int(p=='C')+t+1000000*test
            assert c['shift']==(c['seed']+300000 if p=='C' else None)
            assert c['binary']==binary
            assert all(c[x]==old[x] for x in old if x not in ('arm','source','seed','shift','rep','count','burn','step','leaps'))
            assert all(sha(Path(f))==v for f,v in c['source'].items())
            assert r['info']['reverse']<1e-6 and r['motion']['minFrequency']>0 and r['anchor']<1e-6
            if test:
                assert r['tests'] and r['bank'] is None
                continue
            points=r['points']
            if p=='G' or t==1: assert len(points['pick'])==2
            for z in points['tests']:
                if not z['passed']: print('Derivative warning',j,k,z['index'])
            data=read(d/(k+'blocks.json'))
            audit(data,r)
            current[p,t]=(drift(data),r)
    print(d,'checked',len(seen),'cumulative identifiers')
    return current

def archive(j,base):
    root=base/f'long{j}'
    source=root/HERE/f'batch{j}'
    target=HERE/f'batch{j}'
    assert not target.exists()
    seen=prior_ids()
    for i in range(1,j):
        inspect(i,HERE/f'batch{i}',seen)
    log=(base/f'long{j}.log').read_text()
    stamp=re.findall(r'(?m)^index_commit:? ([0-9a-f]{40})$',log)
    pins=dict(re.findall(r'(?m)^(research-stable|upstream|impurity-preview) ([0-9a-f]{40})$',log))
    assert len(stamp)==1 and len(pins)==3
    timing=[s.strip() for s in log.splitlines() if s.startswith(('wall ','\tUser time','\tSystem time','\tElapsed (wall clock)','\tMaximum resident','\tExit status'))]
    assert len(receipt(source/'sample.sha256'))==12
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        d=Path(tmp)/target.name
        shutil.copytree(source,d)
        write(d/'timing.json',dict(pin=(root/'source.commit').read_text().strip(),index=stamp[0],pins=pins,timing=timing))
        current=inspect(j,d,seen)
        for (p,t),(_,r) in current.items():
            f=root/'work'/HERE/f'batch{j}'/(key(p,t)+'.npz')
            assert sha(f)==r['bank']
            with np.load(f,allow_pickle=False) as bank:
                assert json.loads(bank['meta'].item())==r['cfg']
                close(rows(bank['rows']).reshape(8,16,512,9).sum(2),read(d/(key(p,t)+'blocks.json'))['chunks'])
        (d/'manifest.sha256').write_text(''.join(f'{sha(f)}  {target/f.name}\n' for f in sorted(d.iterdir())))
        d.rename(target)

def joint_start(out):
    def combine(col):
        x=np.array([out[p+str(10+t)][col]['E'] for p,t in COMBOS])
        return np.r_[x[:,0].mean(),np.sqrt((x[:,1:3]**2).sum(0))/4]
    a,b=[combine(z) for z in ('uniformTime','orderedTime')]
    return dict(uniform=a,ordered=b,interaction=np.r_[a[0]-b[0],np.hypot(a[1:],b[1:])])

def collect(count):
    seen=prior_ids()
    fresh={}
    for j in range(1,count+1):
        d=HERE/f'batch{j}'
        for f,v in receipt(d/'manifest.sha256').items(): assert sha(Path(f))==v
        fresh[j]=inspect(j,d,seen)
    def terms(g,t,js):
        phases='GC' if g=='gap' else g
        twists=[0,1] if t in ('diff','both') else [int(t)-10]
        for j in js:
            for p in phases:
                for b in twists:
                    u,r=fresh[j][p,b]
                    w=(-1 if g=='gap' and p=='C' else 1)*((2*b-1) if t=='diff' else 1/len(twists))
                    yield w/len(js),u,r
    out={}
    before=read(OUT/'three.json')['results']
    for g in ('G','C','gap'):
        for t in ('10','11','both','diff'):
            label=g+t
            v=panel(list(terms(g,t,list(fresh))))
            v['repeat']=[]
            for j in fresh:
                z=panel(list(terms(g,t,[j])))
                v['repeat'].append({f:z[f] for f in ('mean','time','start','uniformTime','orderedTime')})
            v['change']={k:diff(v['mean'][k],before[label]['mean'][k]) for k in KEYS}
            out[label]=v
    primary={}
    for p,k,field in [('C11','E','uniformTime'),('C11','B','time'),('C11','Bragg','start'),
                      ('G10','B','mean'),('G11','B','time'),('C11','gainPrice','orderedTime')]:
        name=p+'-'+k+'-'+field
        now=out[p][field][k]
        old=before[p][field][k]
        previous=before[p]['byBatch'][-1][field][k] if p[0]=='G' else old
        primary[name]=dict(current=now,matched=old,previous=previous,
            difference=diff(now,previous),persists=bool(now[0]*previous[0]>0 and abs(now[0])>3*max(now[1:3])),
            excludesOldMagnitude=bool(abs(now[0]-previous[0])>3*max(now[1:3])))
        print(name,np.round(now,6))
    print(joint_start(out))
    for label in ('Gboth','Cboth','gapboth','gap10','gap11'):
        h=out[label]['mean']
        print(label,*[np.round(h[k][:3],6).tolist() for k in ('E','B','gain','gainPrice')])
    return dict(labels=KEYS,repeats=count,primary=primary,results=out,common=joint_start(out),
                previous=joint_start(before))
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('j',type=int,choices=(1,2))
    ap.add_argument('--import-from',type=Path)
    ap.add_argument('--save',action='store_true')
    a=ap.parse_args()
    if a.import_from: archive(a.j,a.import_from)
    d=collect(a.j)
    if a.j==2:
        f=HERE/'long.json'
        if a.save: write(f,d)
        else: assert read(f)==json.loads(json.dumps(d,default=lambda x:x.tolist()))
