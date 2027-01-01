# SPDX-License-Identifier: Apache-2.0
"""Verify complete trajectories at import and reproduce signed contrasts from compact sums."""
from pathlib import Path
import hashlib,json,sys,re,argparse,shutil,tempfile
import numpy as np
sys.path.insert(0,'matched33')
from check import receipt,sha,keep,read,prior,verify,write,OUT
from drift import close,audit,KEYS,rows
from reduce import panel,drift,diff
from stats31 import pool

HERE=Path('response33')
PIN="600f86616eea89a2f80d29d32936d3f023766702"
COMBOS=[('C',1),('G',1),('C',0),('G',0)]

def key(p,t):
    return p+str(10+t)


def prior_ids():
    seen=prior()
    for folder in ('matched33','long33'):
        for path in Path(folder).glob('batch?/*.json'):
            r=read(path)
            if 'cfg' in r:
                keep(r,seen)
    return seen


def source(name):
    if name!='response33/run.sh':
        return sha(Path(name))
    # Production at PIN used the build arm only. Verify that the file changed
    # only in the list of later standalone commands exposed to the user.
    raw=Path(name).read_bytes()
    return hashlib.sha256(raw.replace(b'fit|screen|live|replay_response|signed_response)',
                                      b'fit|screen|fresh|report)')).hexdigest()


def inspect(j,d,seen):
    meta=read(d/'timing.json')
    assert meta['pin']==PIN and 'Exit status: 0' in meta['timing']
    for file in ('test','sample'):
        items=receipt(d/(file+'.sha256'))
        assert len(items)==(4 if file=='test' else 8)
        for f,h in items.items():
            assert sha(d/Path(f).name)==h
    f=receipt(d/'inputs.sha256')
    b=receipt(d/'build.sha256')
    b['work/guide31/values.so']=f.pop('work/guide31/values.so')
    for name,h in f.items():
        assert source(name)==h
    out={}
    for test in (True,False):
        for p,t in COMBOS:
            name=key(p,t)+('test' if test else '')
            r=read(d/(name+'.json'))
            keep(r,seen)
            c=r['cfg']
            assert r['key']==name and c['binary']==b and c['models'][-1]==sha(HERE/f'response{p}.json')
            assert c['models'][:-1]==read(HERE/f'response{p}.json')['models']
            for name,h in c['source'].items():
                assert source(name)==h,name
            assert (c['n'],c['rs'],c['phase'],c['tw'],c['arm'],c['rep'])==(128,33,p,t,'densityResponse',j)
            assert (c['step'],c['leaps'],c['chains'])==(.078 if p=='C' else .068,11,8)
            assert (c['count'],c['burn'])==(((256,2048) if p=='C' else (32,128)) if test else (8192,8192))
            assert c['seed']==95160000+100*j+10*int(p=='C')+t+1000000*test
            assert c['shift']==(c['seed']+300000 if p=='C' else None)
            assert c['guide'] and c['smoke']==test and r['independent']<1.e-6
            assert r['info']['reverse']<1.e-6 and r['anchor']['maxReconstruction']<1.e-6
            if test:
                assert r['tests']['symmetry']<1.e-6 and r['tests']['fusion']<1.e-8
            else:
                audit(r['block'],r)
                out[p,t]=drift(r['block']),r
    return out


def archive(j,base):
    root=base/f'response{j}'
    source=root/HERE/f'batch{j}'
    target=HERE/f'batch{j}'
    assert not target.exists()
    seen=prior_ids()
    for i in range(1,j):
        inspect(i,HERE/f'batch{i}',seen)
    log=(base/f'response{j}.log').read_text()
    stamp=re.findall(r'(?m)^index_commit:? ([0-9a-f]{40})$',log)
    pins=dict(re.findall(r'(?m)^(research-stable|upstream|impurity-preview) ([0-9a-f]{40})$',log))
    assert len(stamp)==1 and len(pins)==3
    timing=[s.strip() for s in log.splitlines() if s.startswith(('wall ','\tUser time','\tSystem time','\tElapsed (wall clock)','\tMaximum resident','\tExit status'))]
    assert len(receipt(source/'sample.sha256'))==8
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
                close(rows(bank['rows']).reshape(8,16,512,9).sum(2),r['block']['chunks'])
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
    before=read('long33/long.json')['results']
    for g in ('G','C','gap'):
        for t in ('10','11','both','diff'):
            label=g+t
            v=panel(list(terms(g,t,list(fresh))))
            v['repeat']=[]
            for j in fresh:
                z=panel(list(terms(g,t,[j])))
                v['repeat'].append({f:z[f] for f in ('mean','time','start','uniformTime','orderedTime')})
            v['change']={k:diff(v['mean'][k],before[label]['mean'][k]) for k in KEYS}
            v['rawSaving']=diff(before[label]['mean']['E'],v['mean']['E'])
            q=v['mean']['gainPrice']
            v['passes']=bool(q[0]>max(.02,3*q[1],3*v['errors']['gainPrice']['maxSE']))
            out[label]=v
    for label in ('Gboth','Cboth','gapboth','gap10','gap11'):
        h=out[label]['mean']
        print(label,*[np.round(h[k][:3],6).tolist() for k in ('E','B','gain','gainPrice')])
    return dict(labels=KEYS,repeats=count,results=out,common=joint_start(out))


def screen():
    r=read(HERE/'screen.json')
    saved={}
    seen=set()
    for p in 'GC':
        step=read(HERE/('response'+p+'.json'))
        assert step['phase']==p and step['K']==5.e5/(128*33**2)
        for d in step['inputs']:
            assert sha(Path(d['file']))==d['cardSHA'] and seen.isdisjoint(d['ids'])
            seen.update(d['ids'])
    for name,a in r['records'].items():
        d=a['src']
        assert sha(Path(d['file']))==d['cardSHA'] and seen.isdisjoint(d['ids'])
        seen.update(d['ids'])
        assert a['model']==sha(HERE/('response'+name[2]+'.json'))
        totals=np.asarray(a['sums'])
        x=totals.sum(0)
        q=np.vstack((x[None],x-totals))
        means=q[:,:,0]/q[:,:,1]
        assert q[:,:,1].min()>0
        for k,form in a['forms'].items():
            v=sum(b*means[:,a['names'].index(k2)] for k2,b in form.items())
            close([v[0],np.sqrt(7)*v[1:].std()],a['stats'][k]['value'])
        saved[name[:2],name[2],int(name[-1])]=a
    for k,tag in [('S','third'),('L','long')]:
        z=pool({i:a for i,a in saved.items() if i[0][0]==k},list(saved['S3','G',0]['forms']))
        assert len(z['batches'])==(1 if k=='S' else 2)
        assert json.loads(json.dumps(z,default=lambda v:v.tolist()))==r[tag]
        print(tag,*[z['all']['gain'][p]['value'] for p in 'GC'])


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Enable assertions')
    ap=argparse.ArgumentParser()
    ap.add_argument('j',type=int,choices=(0,1,2))
    ap.add_argument('--import-from',type=Path)
    ap.add_argument('--save',action='store_true')
    a=ap.parse_args()
    screen()
    if not a.j: sys.exit()
    if a.import_from: archive(a.j,a.import_from)
    d=collect(a.j)
    if a.j==2:
        f=HERE/'direct.json'
        if a.save: write(f,d)
        else: assert read(f)==json.loads(json.dumps(d,default=lambda x:x.tolist()))
