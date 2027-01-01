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
from drift import audit, close, rows, contrast, aggregate, to_dict, se
from reduce import panel, drift
from verify_pulse import historical,inspect as strong_check,ORIGIN
COMBOS=[('C',1)]

OUT=Path('quarter33')
PIN='0beddc78b113e64b01ec34439e5965db386f5c62'


def prior():
    old,seen=historical()
    old[3]=strong_check(Path('pulse33/fresh'),seen)
    for f in Path('map64').glob('batch?/?1?*.json'):
        keep(read(f),seen)
    return [a['C',1][1] for a in old.values()],seen


def inspect(d,seen,j):
    duration=read(d/'timing.json')
    assert duration['pin']==PIN and 'Exit status: 0' in duration['timing']
    hashes={str(path):hashlib.sha256(z).hexdigest() for path,z in generated().items()}
    def source(path):
        return hashes[path] if path in hashes else sha(Path(path))
    for name,n in [('test',1),('sample',2)]:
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
            assert (c['guideDenominator'],c['step'],c['leaps'])==(128,.078,11)
            assert c['seed']==112230011+1000000*test+100*j
            assert c['shift']==(c['seed']+300000 if p=='C' else None)
            assert c['rep']==3+j and c['binary']==b
            assert c['smoke']==test and c['chains']==8 and c['guide']
            assert (c['count'],c['burn'])==(((256,2048) if p=='C' else (32,128)) if test else (12288,8192))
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


def archive(base,j):
    root=base/f'quarter{j}'
    target=OUT/f'batch{j}'
    assert not target.exists()
    log=(base/f'quarter{j}.log').read_text()
    stamp=re.findall(r'(?m)^index_commit:? ([0-9a-f]{40})$',log)
    pins=dict(re.findall(r'(?m)^(research-stable|upstream|impurity-preview) ([0-9a-f]{40})$',log))
    assert len(stamp)==1 and len(pins)==3
    timing=[s.strip() for s in log.splitlines() if s.startswith(('wall ','\tUser time','\tSystem time',
            '\tElapsed (wall clock)','\tMaximum resident','\tExit status'))]
    with tempfile.TemporaryDirectory(dir=OUT) as temp:
        d=Path(temp)/'fresh'
        shutil.copytree(root/OUT/'fresh',d)
        write(d/'timing.json',dict(pin=(root/'source.commit').read_text().strip(),index=stamp[0],pins=pins,timing=timing))
        old,seen=prior()
        for i in range(1,j):
            inspect(OUT/f'batch{i}',seen,i)
        data=inspect(d,seen,j)
        for (p,t),(_,r) in data.items():
            f=root/'work'/OUT/'fresh'/f'{p}1{t}.npz'
            assert sha(f)==r['bank']
            with np.load(f,allow_pickle=False) as z:
                assert json.loads(z['meta'].item())==r['cfg']
                x=z['x']
                assert x.shape==(8,12288,128,2) and x.dtype==np.float64 and np.isfinite(x).all()
                close(rows(z['rows']).reshape(8,24,512,9).sum(2),r['block']['chunks'])
        (d/'manifest.sha256').write_text(''.join(f'{sha(f)}  {target/f.name}\n' for f in sorted(d.iterdir())))
        d.rename(target)


def collect(n):
    old,seen=prior()
    fresh=[]
    for j in range(1,n+1):
        d=OUT/f'batch{j}'
        for f,h in receipt(d/'manifest.sha256').items():
            assert sha(Path(f))==h
        a=inspect(d,seen,j)['C',1][1]
        fresh.append(a)
    def report(cards):
        def values(kind,transform):
            return to_dict(aggregate([(1/len(cards),contrast(transform(np.array(d['block']['chunks'])),kind))
                                      for d in cards]))
        raw=panel([(1/len(cards),drift(r['block']),r) for r in cards])
        raw['quarters']=[values('mean',lambda m:np.split(m,4,axis=1)[i]) for i in range(4)]
        raw['first8192Time']=values('time',lambda m:m[:,:16])
        raw['first8192']=values('mean',lambda m:m[:,:16])
        for k in ('E','B','gain','gainPrice'):
            print(k,'mean / time / quarters',*[np.round(a,5) for a in
                (raw['mean'][k][:3],raw['time'][k][:3],[g[k][0] for g in raw['quarters']])])
        return raw
    print('original')
    original=report(old[:2])
    print('5 leaps')
    strong=report(old[-1:])
    reps=[]
    for j,r in enumerate(fresh):
        print('new',j+1)
        reps.append(report([r]))
    print('fresh')
    live=report(fresh)
    z=live['time']['gainPrice']
    passed=bool(z[0]>3*max(z[1:3]))
    b=live['time']['B']
    limit=b[0]-2*max(b[1:3])
    print('primary',passed,'B minus two errors',limit)
    return dict(original=original,strong=strong,fresh=live,repeats=reps,
                passed=passed,lowerTwoSE=limit)


def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for k,v in a.items():
            compare(v,b[k])
    elif isinstance(a,list) and a and isinstance(a[0],dict):
        assert len(a)==len(b)
        for x,y in zip(a,b):
            compare(x,y)
    else:
        close(a,b)


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('n',type=int,choices=(1,2))
    ap.add_argument('--archive',type=Path)
    ap.add_argument('--write',action='store_true')
    args=ap.parse_args()
    if args.archive:
        archive(args.archive,args.n)
    r=collect(args.n)
    path=OUT/f'summary{args.n}.json'
    if args.write:
        write(path,r)
    elif path.exists():
        compare(r,read(path))
