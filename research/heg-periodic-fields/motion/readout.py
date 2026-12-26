"""Independent batches with paired translation proposals."""
import argparse, json, resource, time
from pathlib import Path
import numpy as np
import stats31
from stats31 import summarize, ratio_rows, write, read, combine, pool
from direct import key, digest, settings
from integrity import inspect
from order import geometry
from plane import data, Plane
from uncertainty import _motion

stats31.OUT = Path('motion/data')
FIELDS = ['E','T','V','B','Bragg','slope','bounded','boundedB']
FLAGS = ['E','B','Bragg','bounded','boundedB']


def analyze(name):
    start = time.monotonic()
    meta = read(name)
    assert meta['status']=='complete'
    cfg = meta['cfg']
    d = data(name)
    for k,v in cfg.items():
        if k!='sha':
            assert d['chainCount' if k=='chains' else k]==v,(name,k,v)
    model = cfg['fit']
    n,r,m,t = (cfg[q] for q in ('n','rs','chains','count'))
    assert cfg==dict(settings(name[2],n,r,name[-4:-2],d['tw'],model,t),sha=cfg['sha'])
    assert cfg['sha']==digest(model)==inspect(name)['modelSHA256']
    assert (d['rev'] is None if d.get('mala') else d['rev']<1e-6)
    with np.load('work/day/'+name+'.npz',allow_pickle=False) as f:
        x,y,reg = f['x'], f['rows'], f['bound']
    assert x.shape==(m,t,n,2) and y.shape==(m,t,8)
    assert all(v.dtype==np.float64 and np.isfinite(v).all() for v in (x,y,reg))
    assert np.array_equal((np.diff(y[:,:,4],axis=1)!=0).sum(1),d['changes'])
    motion = _motion(x,name)
    assert motion['minFrequency']>.30
    q = geometry(n)[1]['Bragg']
    star = np.stack([(abs(np.exp(1j*(a@q.T)).mean(1))**2).mean(1) for a in x])
    del x
    w,e,h,b = y[:,:,:4].transpose(2,0,1)
    one = np.ones_like(w)
    items = {k:ratio_rows(a,w) for k,a in dict(E=e,B=b,T=h,V=e-h,
                         slope=-(e+h)/r,Bragg=star).items()}
    items['pinReg'] = ratio_rows(reg,one)
    streams = [cfg['seed']]
    forms = {}
    if cfg['spin']=='polar':
        assert name.startswith('mxC')
        with np.load('work/grid/shift'+name+'.npz',allow_pickle=False) as f:
            z = f['rows']
        assert z.shape==y.shape and z.dtype==np.float64
        np.testing.assert_array_equal(z[:,:,4:],y[:,:,4:])
        assert np.max(abs(z[:,:,0]))<=1/.35+1e-10
        a,u,v,j = z[:,:,:4].transpose(2,0,1)
        assert meta['shiftSeed']==cfg['seed']+7100000
        streams.extend([cfg['seed']+5000000,meta['shiftSeed']])
        cell = Plane(n,cfg['tw'],'polar',model,True,r).cell
        scale = 4*np.pi/(n*d['p'][0]*np.linalg.det(cell))
        center = round(float(np.mean(y[:,:,4])))
        items.update(bounded=ratio_rows(u,a),boundedB=ratio_rows(j,a),
                     normDiff=ratio_rows(a-scale*w,one),
                     centerDiff=ratio_rows(a*(u-center)-scale*w*(e-center),one))
        forms.update(shift={'bounded':1,'E':-1})
    else:
        assert cfg['spin']=='gasP' and name.startswith('mxG') and (w==1).all()
        np.testing.assert_array_equal(e,y[:,:,4])
        np.testing.assert_array_equal(b,y[:,:,5])
        forms.update(bounded={'E':1},boundedB={'B':1})
    forms.update({k:{k:1} for k in items})
    out = summarize(items,forms)
    if d.get('mala'):
        # Reorder chains so the even-minus-odd diagnostic contrasts the two step sizes.
        assert cfg['step']==[.112,.143] and m%4==0
        index=np.arange(m).reshape(-1,2,2).transpose(0,2,1).ravel()
        steps=summarize({k:v[index] for k,v in items.items()},forms)
        for k,z in out['stats'].items():
            z['steps']=steps['stats'][k]['start']
    for z in out['stats'].values():
        z['ESSperSecond'] = m*t/(meta['seconds']*z['tau'])
    np.testing.assert_allclose(out['stats']['E']['value'],d['E'],atol=1e-6,rtol=0.)
    if cfg['spin']=='polar':
        shift = json.loads(Path('grid/data','shift'+name+'.json').read_text())
        np.testing.assert_allclose(out['stats']['shift']['value'],shift['shift']['value'],atol=1e-6,rtol=0.)
        out.update(scale=scale,center=center)
    out.update(key=name,motion=motion,model=model,modelSHA256=cfg['sha'],streams=streams,
               accept=d['accept'],reversal=d['rev'],seconds=meta['seconds'],peakKiB=meta['peakKiB'],
               postSeconds=time.monotonic()-start,postPeakKiB=resource.getrusage(0).ru_maxrss)
    write('stats_'+name,out)
    print(name,*(np.round(out['stats'][k]['value'],5) for k in ['E','B','Bragg']),
          'weightESS',round(out['weights']['E']['ESS'],3),flush=True)
    return out


def crossing(z,r):
    # E(r') = (r/r')² T + (r/r') V, valid only for the same scaled trial.
    # Use exact delete-chain ratios for the root of the difference.
    def root(T,V):
        return -r*T/V
    T,V=0.,0.
    deltas=[]
    for (_,p,_),a in z.items():
        totals=np.array(a['sums'])[:,[a['names'].index(k) for k in ['T','V']]]
        full=totals.sum(0)
        def rat(v):
            return v[...,0]/v[...,1]
        c=(1 if p=='G' else -1)*2/len(z)
        t,v=c*rat(full)
        T+=t
        V+=v
        deltas.append(c*(rat(full-totals)-rat(full)).T)
    estimate=root(T,V)
    parts=[root(T+u,V+v) for u,v in deltas]
    return dict(T=T,V=V,rs=[estimate,np.sqrt(sum((len(a)-1)*np.var(a) for a in parts))],
             minAbsDen=min(np.min(abs(V+v)) for _,v in deltas))


def summary(n,r,stages,recompute=False):
    assert len(stages)==len(set(stages)) and stages
    z={}
    for i in stages:
        for p in 'GC':
            for t in (0,1):
                k=key(p,n,r,i,t)
                s='stats_'+k
                a=analyze(k) if recompute or not (stats31.OUT/(s+'.json')).exists() else read(s)
                assert a['key']==k and a['modelSHA256']==digest(a['model'])
                z[i,p,t]=a
    streams=[seed for a in z.values() for seed in a['streams']]
    ids=[h for a in z.values() for h in a['motion']['chainIDs']]
    assert len(set(streams))==len(streams) and len(set(ids))==len(ids)
    for p in 'GC':
        assert len({a['modelSHA256'] for (_,q,_),a in z.items() if p==q})==1
    out=pool(z,FIELDS)
    if len(stages)%2==0:
        out['halves']=[pool({k:v for k,v in z.items() if k[0] in half},['E','bounded','B','Bragg'])['all']
                    for half in (stages[:len(stages)//2],stages[len(stages)//2:])]
    out['crossing']=crossing(z,r)
    out['projection']={k:combine([(1/(2*len(stages)),z[i,'C',t]['stats'][k])
                for i in stages for t in (0,1)]) for k in ('shift','normDiff','centerDiff')}
    out['resources']=dict(draws=sum(a['chains']*a['count'] for a in z.values()),
                seconds=sum(a['seconds'] for a in z.values()),peakKiB=max(a['peakKiB'] for a in z.values()))
    out['jobs']=[a['key'] for a in z.values()]
    out['flags']=[]
    out['weights']=[]
    for (i,p,t),a in z.items():
        for k in (['E','bounded'] if p=='C' else ['E']):
            w=a['weights'][k]
            if w['ESS']<.25 or w['maxRelative']>100:
                out['weights'].append([i,p,t,k,w['ESS'],w['maxRelative']])
        for k in (FLAGS if p=='C' else FLAGS[:3])+['pinReg']:
            stats=a['stats'][k]
            if stats['lagLimit']:
                out['flags'].append([i,p,t,k,'lagLimit'])
            tests=['start','time']+(['steps'] if 'steps' in stats else [])
            if k in ['B','boundedB','pinReg']:
                tests+=['value']
            for test in tests:
                u,e=a['stats'][k][test]
                if abs(u)>=3*e:
                    out['flags'].append([i,p,t,k,test,u,e])
    name=f'gap{n}r{r}'+''.join(stages)
    write(name,out)
    print(name,'gap',out['all']['E']['gap']['value'],'bounded',out['all']['bounded']['gap']['value'],
          'flags',len(out['flags']),flush=True)
    return out


if __name__=='__main__':
    arg=argparse.ArgumentParser()
    arg.add_argument('n',type=int)
    arg.add_argument('r',type=int)
    arg.add_argument('stages',nargs='+')
    arg.add_argument('--recompute',action='store_true')
    a=arg.parse_args()
    summary(a.n,a.r,a.stages,a.recompute)
