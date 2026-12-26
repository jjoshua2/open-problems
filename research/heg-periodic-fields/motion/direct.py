"""Day format draws plus two sets of translation shifts."""
from pathlib import Path
import hashlib,json,os,sys,time
from campaign import config, generate
from confirm import langevin
from integrity import inspect
from bounded import remeasure
from plane import data

CROSS={'G':'6a3bfc9ae782429a1fd053e47da61adc4c4cbaab0edab1279dc500975cbf10b5',
       'C':'a462bc08bc7504de4253fe17be481904a6e85b92c6a21f7d9abbd36060f73562'}


def digest(k):
    return hashlib.sha256(Path('day/data',k+'.json').read_bytes()).hexdigest()


def key(p,n,r,stage,t):
    return f'mx{p}{n}r{r}{stage}1{t}'


def settings(p,n,r,stage,t,fit=None,count=8192):
    tag,j=stage[0],int(stage[1:])
    assert 0<=j<10 and 30<=r<=33 and n in [64,128] and p in 'GC' and t in [0,1]
    series='XABCDEFGHIJKLMNPQRSTUVWYZ'.index(tag)
    d=config(p,n,r,t,'T')
    a=(.082,.079,.083,.085,.081,.082) if p=='G' else (.094,.091,.094,.096,.092,.094)
    step=a[j%6]*(1.16 if n==64 else 1)
    d.update(name=key(p,n,r,stage,t),fit=fit or 'guide31'+p+'Cross',
             count=count,seed=30000000+100000*series+j*10000+(n==128)*1000+(r-30)*100+(p=='C')*10+t,
             burn=1920,jitter=.19,step=step,leaps=6+j%2)
    if j in (2,5,8):
        d.update(burn=4096,jitter=0.,step=[.112,.143],leaps=7)
    return d


def run(d,project=True):
    k=d['name']
    record=Path('motion/data',k+'.json')
    file=Path('work/day',k+'.npz')
    cfg=dict(d,sha=digest(d['fit']))
    if k.startswith(('mxG128r31X','mxC128r31X')):
        assert cfg['sha']==CROSS[k[2]]
    if file.exists():
        assert record.exists() and json.loads(record.read_text())['cfg']==cfg,k
        # An interrupted MALA write must never fall through to the HMC generator.
        assert Path('day/data',k+'.json').is_file(),k
        assert bool(data(k).get('mala',False))==isinstance(d['step'],list),k
    else:
        record.write_text(json.dumps(dict(cfg=cfg,status="started"),indent=1)+'\n')
        if isinstance(d['step'],list):
            langevin(d)
    generate(d)
    meta=data(k)
    assert meta['valid'] and bool(meta.get('mala',False))==isinstance(d['step'],list)
    check=inspect(k)
    assert check['modelSHA256']==cfg['sha']
    info=dict(cfg=cfg,maxPinnedError=check['maxError'].tolist(),seconds=meta['seconds'],peakKiB=meta['peakKiB'])
    if d['spin']=='polar' and project:
        os.environ['HEG_REPLAY']='1'
        remeasure(k)
        shift=json.loads(Path('grid/data','shift'+k+'.json').read_text())
        info.update(seconds=info['seconds']+shift['seconds'],peakKiB=max(info['peakKiB'],shift['peakKiB']),
                    shiftSeed=shift['seed'])
    info["status"]="complete"
    record.write_text(json.dumps(info,indent=1,allow_nan=False)+'\n')
    print('complete',k,info['seconds'],time.asctime(time.gmtime()),flush=True)


if __name__=='__main__':
    for stage in sys.argv[1:]:
        assert stage in [f'X{i}' for i in range(6)]
        for p in 'GC':
            for t in (0,1):
                run(settings(p,128,31,stage,t))
