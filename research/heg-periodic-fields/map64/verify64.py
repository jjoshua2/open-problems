# SPDX-License-Identifier: Apache-2.0
"""Verify complete trajectories at import and verify production inputs and signed contrasts from compact sums."""
from pathlib import Path
import json,sys,re,argparse,shutil,tempfile
import numpy as np
sys.path.insert(0,'matched33')
from check import receipt,sha,keep,read,prior,verify,write,OUT
from drift import close,audit,KEYS,rows
from reduce import panel,drift,diff
from stats31 import pool

HERE=Path('map64')
OLD=Path('dilation33/data')
PINS={i:'d7d6ed936295aa8c2ea7490f5b8b73afe3e58127' for i in range(1,5)}
COMBOS=[('C',1),('G',1),('C',0),('G',0)]

def key(p,t):
    return p+str(10+t)


def prior_ids():
    seen=prior()
    for folder in ('matched33','long33','response33','shape33'):
        for path in Path(folder).glob('batch?/*.json'):
            r=read(path)
            if 'cfg' in r:
                keep(r,seen)
    for path in Path("pulse33/fresh").glob("?1?*.json"):
        keep(read(path),seen)
    return seen


def inspect(j,d,seen):
    meta=read(d/'timing.json')
    assert meta['pin']==PINS[j] and 'Exit status: 0' in meta['timing']
    arm='transfer' if j%2 else 'local'
    for file in ('test','sample'):
        items=receipt(d/(file+'.sha256'))
        assert len(items)==(4 if file=='test' else 8)
        for f,h in items.items():
            assert sha(d/Path(f).name)==h
    f=receipt(d/'inputs.sha256')
    b=receipt(d/'build.sha256')
    b['work/guide31/values.so']=f.pop('work/guide31/values.so')
    for name,h in f.items():
        assert sha(Path(name))==h
    out={}
    for test in (True,False):
        for p,t in COMBOS:
            name=key(p,t)+('test' if test else '')
            r=read(d/(name+'.json'))
            keep(r,seen)
            c=r['cfg']
            assert r['key']==name and c['binary']==b and c['models'][-1]==sha(HERE/f'fit{p}.json')
            assert c['models'][:-1]==read(HERE/f'fit{p}.json')['models']
            for name,h in c['source'].items():
                assert sha(Path(name))==h,name
            assert (c['n'],c['rs'],c['phase'],c['tw'],c['arm'],c['rep'])==(64,33,p,t,arm,j)
            assert (c['step'],c['leaps'],c['chains'])==(.093 if p=='C' else .082,7,8)
            assert (c['count'],c['burn'])==(((256,2048) if p=='C' else (32,128)) if test else (8192,8192))
            assert c['seed']==104860000+100*j+10*int(p=='C')+t+1000000*test
            assert c['shift']==(c['seed']+300000 if p=='C' else None)
            assert c['guide'] and c['smoke']==test and r['independent']<1.e-6
            assert r['info']['reverse']<1.e-6 and r['anchor']['maxReconstruction']<1.e-6
            if test:
                assert r['tests']['symmetry']<1.e-6 and r['tests']['fusion']<1.e-8
            else:
                for point in r['point']:
                    assert np.all(np.abs(point['errors'])<=1.e-5+np.array(point['roundoff']))
                    assert max(point['weighted'])<1.e-8
                audit(r['block'],r)
                out[p,t]=drift(r['block']),r
    return out


def archive(j,base):
    root=base/f'target{j}'
    source=root/HERE/f'batch{j}'
    target=HERE/f'batch{j}'
    assert not target.exists()
    seen=prior_ids()
    for i in range(1,j):
        inspect(i,HERE/f'batch{i}',seen)
    log=(base/f'target{j}.log').read_text()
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

def verify_ratios(a):
    sums=np.asarray(a['sums'])
    x=sums.sum(0)
    m=np.vstack((x[None],x-sums))
    mu=m[:,:,0]/m[:,:,1]
    assert m[:,:,1].min()>0 and a['chains']==len(sums)
    for k,f in a['forms'].items():
        z=sum(h*mu[:,a['names'].index(u)] for u,h in f.items())
        close([z[0],np.sqrt(len(sums)-1)*z[1:].std()],a['stats'][k]['value'])


def check_screen():
    s=read(HERE/'screen64.json')
    inputs=set()
    for p in 'GC':
        step=read(HERE/f'fit{p}.json')
        assert step['transfer']['source']==sha(Path('shape33')/f'shape{p}.json')
        assert step['transfer']['absent']==[] and step['phase']==p
        assert step['models'][-1]==sha(OLD/f'fit128{p}.json')
        assert step['models'][:-1]==read(OLD/f'local64{p}10r0.json')['cfg']['models']
        for a in step['sources']+[s['records'][key(p,t)]['src'] for t in (0,1)]:
            card=read(OLD/(a['name']+'.json'))
            assert a['bank']==card['bank']
            close(a['energy'],card['stats']['E']['value'])
            assert inputs.isdisjoint(a['ids'])
            inputs.update(a['ids'])
        for t in (0,1):
            d=s['records'][key(p,t)]
            verify_ratios(d)
            assert d['model']==sha(HERE/f'fit{p}.json')
            for m in d['rotation'].values():
                assert max(m['maxLogTVgrad'])<1.e-5
    for k in ('transfer','local'):
        assert s['passed'][k]==all(a['overlap'][k] and a['overlap']['core'] for a in s['records'].values())


def direct(fresh,js):
    def terms(g,t):
        phases='GC' if g=='gap' else g
        twists=[0,1] if t in ('diff','both') else [int(t)-10]
        for j in js:
            for p in phases:
                for b in twists:
                    u,r=fresh[j][p,b]
                    w=(-1 if g=='gap' and p=='C' else 1)*((2*b-1) if t=='diff' else 1/len(twists))
                    yield w/len(js),u,r
    out={}
    for g in ('G','C','gap'):
        for t in ('10','11','both','diff'):
            v=panel(list(terms(g,t)))
            out[g+t]=v
            if t=='both':
                row=v['mean']
                print(js,g,*[np.round(row[k][:3],6).tolist() for k in ('E','B','gain','gainPrice')])
    return out


def collect(count):
    seen=prior_ids()
    fresh={}
    paired={}
    tailcount=[]
    for j in range(1,count+1):
        d=HERE/f'batch{j}'
        for f,v in receipt(d/'manifest.sha256').items():
            assert sha(Path(f))==v
        fresh[j]=inspect(j,d,seen)
        cross=read(HERE/f'cross{j}.json')
        assert cross['source']==sha(HERE/'cross64.py')
        for p,t in COMBOS:
            card=d/(key(p,t)+'.json')
            a=read(card)
            r=cross['records'][key(p,t)]
            verify_ratios(r)
            arm=a['cfg']['arm']
            assert r['card']==sha(card) and arm==r['arm']
            close(r['stats']['gain'+arm.title()]['value'],a['stats']['gainPrice']['value'])
            assert set().union(*(set(v['which']) for v in r['tails']))==set(a['influence'])
            for m in r['tails']:
                for label in m['which']:
                    assert m['index']==a['influence'][label]['index']
                    close(m['row'],a['influence'][label]['row'])
                tailcount.append(m['checks'][1]['passed'])
            paired[j,p,t]=r
    arms={}
    for arm in ('transfer','local'):
        js=[j for j in fresh if paired[j,'C',0]['arm']==arm]
        if js:
            arms[arm]=direct(fresh,js)
    results=pool(paired,list(paired[1,'G',0]['forms']))
    def passed(k,p):
        x=results['all'][k][p]
        return bool(x['value'][0]>max(.03,3*x['value'][1],3*x['maxBlockSE']))
    gates={p:dict(transfer=passed('gainTransfer',p),local=passed('gainLocal',p),
                  midpoint=passed('overTransfer',p) and passed('overLocal',p)) for p in 'GC'}
    for k in ('gainTransfer','gainLocal','advantage','gainMid','bend'):
        z=results['all'][k]
        print(k,*[np.round([*z[p]['value'],z[p]['maxBlockSE']],6).tolist() for p in 'GC'])
    print(gates,len(tailcount),sum(tailcount))
    return dict(direct=arms,paired=results,gates=gates,checked=len(tailcount),strict=sum(tailcount))


if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('--archive',nargs=2,metavar=('ROOT','J'))
    ap.add_argument('--count',type=int,choices=tuple(PINS))
    ap.add_argument('--write',action='store_true')
    args=ap.parse_args()
    check_screen()
    if args.archive:
        archive(int(args.archive[1]),Path(args.archive[0]))
    if args.count:
        out=collect(args.count)
        file=HERE/f'results{args.count}.json'
        if args.write:
            write(file,out)
        elif file.exists():
            def compare(a,b):
                if isinstance(a,dict):
                    assert a.keys()==b.keys()
                    for k in a:
                        compare(a[k],b[k])
                else:
                    close(a,b)
            compare(out,read(file))
