# SPDX-License-Identifier: Apache-2.0
"""Archive one finished export without its coordinate banks. Verify inputs even in compact replay."""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile
import numpy as np
from drift import blocks, write, read, audit

OUT=Path('matched33')
ROOT=Path('dilation33')
PIN='9ee125e026a70e7ae0612a802832164910ef8adf'
def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
def receipt(f):
    a=f.read_text().splitlines()
    assert len(a)==len(set(a)) and all(len(row.split())==2 for row in a)
    return {row.split()[1]:row.split()[0] for row in a}
def verify_source(j,manifest):
    for key,value in manifest.items():
        path=Path(key)
        if path.name in ['fresh128.py','freshC.py']:
            base=94200100 if path.stem=='fresh128' else 94400110
            text=path.read_text().replace(str(base),str(base+100*j))
            if path.stem=='freshC':
                text=text.replace('32 if test else 1024','32 if test else 4096')
            assert hashlib.sha256(text.encode()).hexdigest()==value,key
        else:
            assert sha(path)==value,key
def keep(record,seen):
    ids=list(record['motion']['chainIDs'])
    c=record['cfg']
    ids+=[c['seed']]
    if c['shift'] is not None:
        ids.append(c['shift'])
    assert len(set(ids))==len(ids) and seen.isdisjoint(ids),record['key']
    seen.update(ids)
def prior():
    seen=set()
    # The historical Local smoke shifts use Philox with the same two
    # integer labels as the later PCG64DXSM short crystal motion.
    # Reject same-engine reuse everywhere and any new numerical overlap.
    shifts=set()
    for h in ['carry','local','directC','fresh128G']:
        for f in (ROOT/'data').glob(h+'*.json'):
            r=read(f)
            if 'cfg' in r:
                c=r['cfg']
                ids=r['motion']['chainIDs']+[c['seed']]
                assert len(set(ids))==len(ids) and seen.isdisjoint(ids)
                seen.update(ids)
                if c['shift'] is not None:
                    assert c['shift'] not in shifts
                    shifts.add(c['shift'])
    assert seen.intersection(shifts)=={94400110,94400111}
    return seen|shifts
def key(phase,t):
    return ('directC' if phase=='C' else 'fresh128G')+str(t+10)
def verify(j,dest,seen):
    meta=read(dest/'receipt.json')
    assert meta['pin']==PIN and meta['batch']==j
    verify_source(j,meta['inputs'])
    for fn,v in meta['results'].items():
        assert sha(dest/Path(fn).name)==v
    for p in 'GC':
        for t in (0,1):
            k=key(p,t)
            for test in (True,False):
                name=k+('test' if test else '')
                r=read(dest/(name+'.json'))
                c=r['cfg']
                keep(r,seen)
                seed=(94200100 if p=='G' else 94400110)+100*j+t+1000000*test
                assert (c['phase'],c['n'],c['tw'],c['rs'],c['smoke'],c['seed'])==(p,128,t,33,test,seed)
                assert c['guide'] and c['shift']==(seed+300000 if p=='C' else None)
                assert c['chains']==8 and c['burn']==(128 if test else 4096)
                assert c['count']==(32 if test else 4096) and c['startSweeps']==96
                old=read(ROOT/'data'/(name+'.json'))['cfg']
                assert all(c[z]==old[z] for z in old if z not in ('seed','shift','source','binary','count'))
                verify_source(j,c['source'])
                assert c['binary']==meta['binary']
                assert r['info']['reverse']<1e-6 and r['motion']['minFrequency']>0
                if test:
                    assert r['tests'] and r['bank'] is None
                else:
                    assert len(r['bank'])==64
                    audit(read(dest/(k+'blocks.json')), r)
    print(dest,'checked',len(meta['results']),'cards and 4 banks',len(seen),'cumulative IDs')
def archive(base,j):
    path=base/f'batch{j}'
    inp=receipt(path/'new-inputs.sha256')
    res=receipt(path/'new-results.sha256')
    binary=receipt(path/'work/dilation33/build.sha256')
    assert len(inp)==8 and len(res)==12 and len(binary)==10
    for group in (inp,res,binary):
        assert all(sha(path/f)==v for f,v in group.items())
    log=(base/f'run{j}.log').read_text()
    index=re.findall(r'(?m)^index_commit:? ([0-9a-f]{40})$',log)
    assert len(index)==1 and 'Exit status: 0' in log
    pins=dict(re.findall(r'(?m)^(research-stable|upstream|impurity-preview) ([0-9a-f]{40})$',log))
    assert len(pins)==3
    timing=[s.strip() for s in log.splitlines() if s.startswith(('wall ','\tUser time','\tSystem time','\tElapsed (wall clock)','\tMaximum resident','\tExit status'))]
    meta=dict(pin=(path/'source.commit').read_text().strip(),batch=j,index=index[0],pins=pins,
              inputs=inp,results=res,binary=binary,timing=timing)
    target=OUT/f'batch{j}'
    assert not target.exists()
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        d=Path(tmp)/target.name
        d.mkdir()
        write(d/'receipt.json',meta)
        for f in res:
            shutil.copyfile(path/f,d/Path(f).name)
        for p in 'GC':
            for t in (0,1):
                k=key(p,t)
                r=read(d/(k+'.json'))
                fn=path/'work/dilation33'/(k+'.npz')
                assert sha(fn)==r['bank']
                with np.load(fn,allow_pickle=False) as bank:
                    assert json.loads(bank['meta'].item())==r['cfg']
                    y=bank['rows']
                write(d/(k+'blocks.json'),blocks(y,r))
        seen=prior()
        for q in range(1,j):
            verify(q,OUT/f'batch{q}',seen)
        verify(j,d,seen)
        (d/'manifest.sha256').write_text(''.join(f'{sha(f)}  {target/f.name}\n' for f in sorted(d.glob('*.json'))))
        d.rename(target)
if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('batch',type=int,choices=range(1,4))
    ap.add_argument('--import-from',type=Path)
    a=ap.parse_args()
    if a.import_from:
        archive(a.import_from,a.batch)
    else:
        ids=prior()
        for j in range(1,a.batch+1):
            d=OUT/f'batch{j}'
            for src,h in receipt(d/'manifest.sha256').items():
                assert sha(Path(src))==h
            verify(j,d,ids)
