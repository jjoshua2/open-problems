# SPDX-License-Identifier: Apache-2.0
"""Reproduce signed estimates from saved blocks and compare sampler changes."""
from pathlib import Path
import argparse
import hashlib
import json
import re
import shutil
import tempfile

import numpy as np

from prepare_strong import generated
from check import read, sha, keep, receipt, write
from drift import audit, close, rows
from reduce import panel, drift
from verify_shape import prior_ids, inspect as previous, COMBOS, HERE as ORIGIN

OUT=Path('pulse33')
PIN='a09dea0acf69fbffb19b88c332790b1a66eb4e20'


def historical():
    seen=prior_ids()
    old={}
    for j in (1,2):
        d=ORIGIN/f'batch{j}'
        for path,h in receipt(d/'manifest.sha256').items():
            assert sha(Path(path))==h
        old[j]=previous(j,d,seen)
    return old,seen


def inspect(d,seen):
    duration=read(d/'timing.json')
    assert duration['pin']==PIN and 'Exit status: 0' in duration['timing']
    hashes={str(path):hashlib.sha256(z).hexdigest() for path,z in generated().items()}
    def source(path):
        return hashes[path] if path in hashes else sha(Path(path))
    for name,n in [('test',4),('sample',8)]:
        files=receipt(d/(name+'.sha256'))
        assert len(files)==n
        for f,h in files.items():
            assert sha(d/Path(f).name)==h
    b=receipt(d/'build.sha256')
    codes=receipt(d/'inputs.sha256')
    b['work/guide31/values.so']=codes.pop('work/guide31/values.so')
    for f,h in codes.items():
        assert source(f)==h
    fresh={}
    for test in (True,False):
        for p,t in COMBOS:
            stem=f'{p}1{t}'+('test' if test else '')
            r=read(d/(stem+'.json'))
            keep(r,seen)
            c=r['cfg']
            assert (c['guideDenominator'],c['step'],c['leaps'])==(128,.088 if p=='G' else .098,5)
            assert c['seed']==99140000+1000000*test+10*int(p=='C')+t
            assert c['shift']==(c['seed']+300000 if p=='C' else None)
            assert c['rep']==3 and c['binary']==b
            assert c['smoke']==test and c['chains']==8 and c['guide']
            assert (c['count'],c['burn'])==(((256,2048) if p=='C' else (32,128)) if test else (16384,8192))
            parent=read(ORIGIN/'batch1'/(stem+'.json'))['cfg']
            for k in ['phase','arm','models','tw','n','rs','initial','startSweeps']:
                assert c[k]==parent[k]
            assert set(hashes)<=c['source'].keys()
            for file,h in c['source'].items():
                assert source(file)==h,file
            assert r['explicit']<1.e-8 and r['anchor']['maxReconstruction']<1.e-6
            assert r['independent']<1.e-6 and r['info']['reverse']<1.e-6
            for z in r['point']:
                assert np.all(abs(np.array(z['errors']))<=1.e-5+np.array(z['roundoff']))
                assert max(z['weighted'])<1.e-8
            if test:
                assert r['tests']['symmetry']<1.e-6 and r['tests']['fusion']<1.e-8
            else:
                audit(r['block'],r)
                fresh[p,t]=drift(r['block']),r
    return fresh


def archive(base):
    root=base/'strong'
    target=OUT/'fresh'
    assert not target.exists()
    log=(base/'strong.log').read_text()
    stamp=re.findall(r'(?m)^index_commit:? ([0-9a-f]{40})$',log)
    pins=dict(re.findall(r'(?m)^(research-stable|upstream|impurity-preview) ([0-9a-f]{40})$',log))
    assert len(stamp)==1 and len(pins)==3
    timing=[s.strip() for s in log.splitlines() if s.startswith(('wall ','\tUser time','\tSystem time',
            '\tElapsed (wall clock)','\tMaximum resident','\tExit status'))]
    with tempfile.TemporaryDirectory(dir=OUT) as temp:
        d=Path(temp)/'fresh'
        shutil.copytree(root/target,d)
        write(d/'timing.json',dict(pin=(root/'source.commit').read_text().strip(),index=stamp[0],pins=pins,timing=timing))
        data=inspect(d,historical()[1])
        for (p,t),(_,r) in data.items():
            f=root/'work'/target/f'{p}1{t}.npz'
            assert sha(f)==r['bank']
            with np.load(f,allow_pickle=False) as z:
                assert json.loads(z['meta'].item())==r['cfg']
                x=z['x']
                assert x.shape==(8,16384,128,2) and x.dtype==np.float64 and np.isfinite(x).all()
                close(rows(z['rows']).reshape(8,32,512,9).sum(2),r['block']['chunks'])
        (d/'manifest.sha256').write_text(''.join(f'{sha(f)}  {target/f.name}\n' for f in sorted(d.iterdir())))
        d.rename(target)


def collect():
    d=OUT/'fresh'
    for f,h in receipt(d/'manifest.sha256').items():
        assert sha(Path(f))==h
    data,seen=historical()
    data[3]=inspect(d,seen)
    def group(mix):
        result={}
        for g in ['G','C','gap']:
            for t in ['10','11','both','diff']:
                items=[]
                for j,a in mix.items():
                    for (p,k),(q,r) in data[j].items():
                        if g not in ('gap',p) or t not in ('both','diff',str(10+k)):
                            continue
                        w=a*(-1 if g=='gap' and p=='C' else 1)
                        w*=.5 if t=='both' else (2*k-1 if t=='diff' else 1)
                        items.append((w,q,r))
                result[g+t]=panel(items)
        return result
    new=group({3:1})
    old=group({1:.5,2:.5})
    diff=group({1:-.5,2:-.5,3:1})
    def flag(r):
        a=r['errors']['E']
        return bool(abs(a['value'][0])>3*max(a['value'][1],a['maxSE']))
    inconsistent=[k for k,z in diff.items() if flag(z)]
    allowed=not any(k.endswith('both') for k in inconsistent)
    result=dict(fresh=new,old=old,change=diff,inconsistent=inconsistent)
    if allowed:
        result['combined']=group({1:.25,2:.25,3:.5})
    checks={}
    for label,f,k in [('C11','time','gainPrice'),('C11','time','B'),('Cboth','mean','B'),
                      ('C11','uniformTime','E'),('C10','time','gain'),('G10','start','E')]:
        a,b=old[label][f][k],new[label][f][k]
        repeated=bool(a[0]*b[0]>0 and abs(b[0])>3*max(b[1:3]))
        checks[label+f+k]=dict(previous=a,current=b,repeat=repeated)
        print(label,f,k,np.round(b[:3],6),repeated)
    result['checks']=checks
    for g in ('fresh','combined'):
        if g in result:
            for k in ['Gboth','Cboth','gap10','gap11','gapboth']:
                a=result[g][k]
                print(g,k,np.round(a['mean']['E'][:3],6),round(a['errors']['E']['maxSE'],5))
    return result


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('--base',type=Path)
    args=ap.parse_args()
    if args.base:
        archive(args.base)
    result=collect()
    record=OUT/'pulse.json'
    if args.base:
        write(record,result)
    else:
        assert read(record)==json.loads(json.dumps(result,default=lambda x:x.tolist()))
