"""Follow-up on the two largest cells. Fit from the pilot only."""
from argparse import Namespace
from project import project
from run import sample
from pathlib import Path
from extend.readout import write
from analyze import decide
import csv, sys, numpy as np

cases={'pyrochlore-4x4x4_256-new':512, 'shuriken_384':256}
seeds=902071,902137
def fit(name):
    return next(r for r in project(f'out/train-{name}.npz') if r[0]==.4)

def paths(name):
    return [f'out/resid-{name}-{seed}.npz' for seed in seeds]

def measure():
    for name,steps in cases.items():
        r=fit(name)
        print(name,r,flush=True)
        assert 0<r[1]<2 and 0<r[2]<2
        for seed,path in zip(seeds,paths(name)):
            sample(Namespace(state=f'extend/{name}.npz',out=path,seed=seed,mix=.05,
                steps=steps,chains=16,burn=128,thin=2,scale=float(r[1]),
                quadratic=float(r[2]),trap=None,reference=False))

def analyze_runs():
    with open('extend/baselines.csv') as f:
        prev={r['instance_id']:r for r in csv.DictReader(f)}
    data={}
    for name in cases:
        d=decide(paths(name),prev)
        r=fit(name)
        np.testing.assert_allclose([d['runs'][0]['info'][k] for k in ('scale','quadratic')],r[1:3],atol=1e-10,rtol=0)
        d.update(pilot_projection=r)
        d['clean_vs_index']=bool(d.pop('record') and d['min_group_hill']>=2)
        e,s=(-.43913,.00004) if name=='shuriken_384' else (-.49045,.00014)
        d['archive_native']=[e,s]
        d['z_vs_archive']=(e-d['all']['mean'])/np.hypot(s,d['all']['sigma'])
        data[name]=d
        print(name,d['all'],d['clean_vs_index'],d['prior_z'],d['min_group_hill'],d['issues'],d['z_vs_archive'])
    write('extend/residual.json',data)

if __name__=='__main__':
    if sys.argv[1:] == ['measure']: measure()
    else: analyze_runs()
