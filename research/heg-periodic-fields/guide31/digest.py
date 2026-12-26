"""Compact summary and references back to individual estimates."""
from pathlib import Path
import sys
import numpy as np
from stats31 import read,write,OUT
from report31 import tag,archived


def small(rec):
    return dict(value=rec['value'],maxBlockSE=rec['maxBlockSE'],lagSE=rec['lagSE'])


def dist(z):
    return {k:small(v) for k,v in z.items()}


def slices(r,field):
    return dict(pooled=dist(r['all'][field]),
                twists={k:dist(t[field]) for k,t in r['twists'].items()},
                batches={k:dist(t[field]) for k,t in r['batches'].items()})


def amplitudes(file,metrics):
    z=read(file)
    return dict(source=file+'.json',overlap={k:z[k] for k in ['minOverlap','minDelete','minSigned']},
                fields={k:slices(z,k) for k in metrics})


def main(reps):
    d=read('gap'+reps)
    arms=[read(tag(p,i,t)) for p in 'GC' for i in reps for t in range(2)]
    base=archived('direct128r31TUVWXYZ')['comparison']
    a,b=base["E"]
    c,e=d["all"]["E"]["gap"]["value"]
    r=dict(model="gridG128r31D and gridC128r31D",units="microhartree/e except Bragg=S(G)/N",
           sign="gap = fluid minus crystal, gain = old minus new",
           direct=slices(d,"E"),checks=d["checks"],projection=d["projection"],
           previous=base["E"],freshMinusPrevious=[c-a,np.hypot(e,b)],
           resources=d["resources"],observables={k:dist(d["all"][k]) for k in ("B","T","V","slope","Bragg")})
    r['diagnostics']={}
    for p in "GC":
        jobs=[read(tag(p,i,t)) for i in reps for t in range(2)]
        def interval(fn):
            vals=list(map(fn,jobs))
            return [min(vals),max(vals)]
        r['diagnostics'][p]=dict(ESS=interval(lambda v:v['weights']['E']['ESS']),
                                maxWeight=interval(lambda v:v['weights']['E']['maxRelative']),
                                tau=interval(lambda v:v['stats']['E']['tau']),
                                ESSperSecond=interval(lambda v:v['stats']['E']['ESSperSecond']),
                                variance=interval(lambda v:v['stats']['E']['influenceVariance']),
                                minMotion=interval(lambda v:v['motion']['minFrequency']),
                                maxRawError=max(max(v["maxError"]) for v in jobs))
    r["amplitudes"]={}
    for s in ('UV',reps):
        r['amplitudes']['transfer'+s]=amplitudes("gain128r31"+s,
                            ["SmoothGain","PoolGain","PoolOverSmooth","AwayOverSmooth","Pool"])
    if (OUT/("cross"+reps+".json")).exists():
        for s in ('Z',reps):
            r['amplitudes']['cross'+s]=amplitudes('cross'+s,
                                ["CrossGain","overSmooth","overPool","overFull","Cross"])
        r["force"]={p:{k:read("step"+p)[k] for k in
                 ["apparent","corrected","alpha","predicted","ridge","low","seconds"]} for p in 'GC'}
    write('digest',r)
    print('D gap',r['direct']['pooled']['gap'])
    print('checks',r['checks'])
    for k,v in r['amplitudes'].items():
        for u,a in v['fields'].items():
            print(k,u,*[np.round(a['pooled'][p]['value'],5) for p in ('G','C','gap')])


if __name__=='__main__':
    main(''.join(sys.argv[1:]) or '345')
