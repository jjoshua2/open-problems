# SPDX-License-Identifier: Apache-2.0
"""Replay the three locks in separate processes to isolate legacy case registries."""
import sys
import numpy as np
from replay_wave import checks,same,read

def verify26():
    import spin_lock as sl,spin_run as run,spin_mix,spin_split as st,spin_path,probe_spin
    same({name:st.split(name) for name in st.names},read('spin_split'))
    same(spin_path.audit(),read('spin26/path'))
    same(probe_spin.failed(),read('spin26/raw'))
    same(sl.plan(),read('spin_forecasts'))
    for n,k in sl.cells.items():
        same(sl.instance(n),read('instances/'+k))
        same(sl.params(),dict(np.load(sl.file(n))))
        checks(read('spin26/'+n+'_validation'))
    run.activate()
    data={j:run.assess(j) for j in sl.labels}
    same(data,read('spin26/outcomes'))
    same(run.score(data),read('spin26/tests'))
    same({n:spin_mix.probe(n) for n in sl.labels[1:]},read('spin26/mix'))
    for entry in read('spin26/mix_pressure').values():assert max(entry.values())<0

def verify50():
    import spin_fifty as sf,spin_score50 as score
    inst,p=sf.generate()
    same(inst,read('instances/'+sf.k))
    same(p,dict(np.load(sf.root/(sf.k+'_model.npz'))))
    same(sf.plan(),read('spin50_forecast'))
    checks(read('spin26/outer_validation'))
    sf.activate()
    same(score.compare(),read('spin26/outer_results'))

def verify14():
    import spin_dense as sd,spin14_input as rd,spin_score14 as score
    inst,p=sd.generate()
    same(inst,read('instances/'+sd.k))
    same(p,dict(np.load(sd.root/(sd.k+'_model.npz'))))
    for j,x in rd.adapted()[1].items():
        np.testing.assert_array_equal(x,np.load(rd.working)[j])
    same(sd.plan(),read('spin14_forecast'))
    same(sd.matrix_predictions(),read('shell_forecast'))
    checks(read('radius14/dense_validation'))
    rd.activate()
    same(score.compare(),read('radius14/outcomes'))

def verify_modes():
    import spin_response as sr, spin_rank as rk,spin_metric,spin_null as sn
    same(sr.report(rk.initial),read('spin26/response'))
    same(rk.study(rk.initial+list(rk.ex.cases)),read('spin26/rank'))
    same(spin_metric.study(),read('spin26/metric'))
    same({n:sn.assess(n) for n in sn.trials},read('spin26/finite'))
    import spin_uncertainty
    same(spin_uncertainty.study(),read("spin26/uncertainty"))
if __name__=='__main__':
    {'26':verify26,'50':verify50,'14':verify14,'modes':verify_modes}[sys.argv[1]]()
    print('Replayed',sys.argv[1])
