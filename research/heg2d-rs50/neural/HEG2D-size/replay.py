# SPDX-License-Identifier: Apache-2.0
"""Rebuild summaries without resampling, including every flagged batch."""
from base import *
import size_rule as sr, size_eval as ev, common_seed as cs, fix_spin as fs
import tail, half_spin as hs, holdout as ho, corrected as cr, portable, rare_stats
import density_path as dp, test_density, convention, compare_mae

def same(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys(),a.keys()^b.keys()
        for j in a:same(a[j],b[j])
    elif isinstance(a,str) or isinstance(a,list) and (not a or isinstance(a[0],str)):
        assert a==b
    else:np.testing.assert_allclose(a,b,atol=2e-9,rtol=1e-8)

def read(name):
    return json.loads(Path(name+'.json').read_text())

def z(folder,k,tag='arms'):
    return np.load(Path(folder,k+'_'+tag+'.npz'))['z']

def relative(i,j,t):
    a,b=i['interaction'][:2]
    c,d=j['interaction'][:2]
    return np.log(a/c)/np.log(t),np.hypot(b/a,d/c)/np.log(t)

if __name__=='__main__':
    for k in sr.cells:
        same(ev.measure(k,z('draws',k)),read('results')[k])
        same(ev.control_stats(k,z('draws',k,'ctrl'),sr.candidates(k),'draws'),read('controls')[k])
        same(ev.measure(k,z('common',k),'common',cs.state(k)),read('common')[k])
    same(ev.control_stats(cs.pol,z('common',cs.pol,'ctrl'),cs.single(cs.pol)[1],'common'),read('spin_control'))
    for k in fs.experiments:
        if k!=ho.rare40:same(fs.summary(k,z('charge',k)),read('charge')[k])
    for k in fs.experiments[:2]:
        same(ev.control_stats(k,z('charge',k,'tail'),tail.spin_models(k)[1],'charge'),read('tail')[k])
    for k in hs.keys:
        if k!=ho.rare40:same(hs.report_half(k,z('half',k)),read('half')[k])
    for folder,k in ho.runs.items():
        if k!=ho.rare40:same(ho.report_one(folder),read('held')[folder])
    # No use of the invalid 37/40 comparator. Rebuild only the retained quantities.
    k=ho.rare40
    for folder,path,name,key in [('charge',fs.path(k),'charge',k),('half',hs.model(k),'half',k),
                                ('long40',ho.weight('long40'),'held','long40')]:
        d=ev.measure(k,z(folder,k),folder,path)
        d.pop('forecast_z')
        if folder=='half':
            d['vs_charge']={}
            for j,i in [('base',0),('rec_fix',7)]:
                m,s=contrast([z('charge',k)[i]],[1])
                x,t=contrast([z('half',k)[i]],[1])
                d['vs_charge'][j]=[m-x,np.hypot(s,t)]
        same(d,{j:v for j,v in read(name)[key].items() if j not in ('minus_fitted','fitted')})
    same(cr.summarize(),read('corrected'))
    same(rare_stats.table(),read('rare_stats'))
    for folder in dp.cases:
        same(dp.report(folder),read('density_path')[folder])
        assert read('density_path')[folder]['derivative_error']<.0003
    for path in Path('.').glob('*checks.json'):
        for case in json.loads(path.read_text()).values():
            scores=case if path.name=='tail_checks.json' else case['stress']
            assert max(scores.values())<0
            if 'energy' in case:assert max(v for j,v in case.items() if j!='stress')<1e-5
    for path in Path('rare').glob('*verify.json'):
        assert max(np.max(q) for q in json.loads(path.read_text()).values())<1e-5
    assert min(read('active')['log_change'])>10 and max(read('active')['kinetic_error'])<1e-6
    for k,p in [(ho.unseen,ho.weight('from26')),(cs.bal,cs.state(cs.bal)),
                (fs.experiments[-1],fs.path(fs.experiments[-1]))]+[(k,hs.model(k)) for k in hs.keys]:
        n,r,up,L=box(k)
        inst,gen=portable.generate(n,r,up==n)
        same(gen,dict(np.load(p)))
        assert inst==read('instances/'+k)
    same(test_density.assess(read('density_path')['long29']),read('future'))
    same(compare_mae.summarize(),read('comparison'))
    for key in convention.tests:same(convention.report(key),read('convention')[key])
    for k in test_density.keys:
        inst,gen=portable.generate(29,box(k)[1],True)
        same(gen,dict(np.load(test_density.model(k))))
        assert inst==read('instances/'+k)
    print('Secants at 37,42',relative(read('half')[hs.keys[-1]],read('held')['long40'],2),
          relative(read('charge')[fs.experiments[-1]],read('common')[cs.bal],1.5))
    print('All 17 direct ensembles, archived controls, density responses, contact results and eight trials verified.')
