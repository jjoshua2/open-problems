# SPDX-License-Identifier: Apache-2.0
"""Audit locked and exploratory comparisons. With --full also rerun mesh and volume tests."""
import sys
import numpy as np
from replay import read
from replay_modes import same
import wave_bank as wb, wave_score as ws, wave_forecast as wf, mode_bank as mb
import wave_wide, spin_edge, exchange_test, gaussian_moments

def checks(data):
    for rec in data.values():
        assert max(rec.get('stress',{'empty':-1}).values())<0
        assert all(abs(v)<1.e-5 for j,v in rec.items() if j!='stress')

def replay(full):
    with wb.convention():
        for name,k in wf.keys.items():
            inst,p,_=wf.trial(k)
            same(inst,read('instances/'+k))
            same(p,dict(np.load(wf.file(k))))
            same(wf.forecast(name),read('wave_predictions')[name])
        for name in ws.allnames:
            mb.check(name)
            same(ws.score(name),read('wave_results/'+name))
            checks(read('wave_results/'+name+'_validation'))
        checks(read('wide_checks'))
        same(wave_wide.report(),read('wide_results'))
        for name in spin_edge.test:
            same(spin_edge.assess(name),read('edge/'+name))
        same(exchange_test.compare(),read('exchange_results'))
        same(gaussian_moments.verify(),read('gaussian_moments'))
        import wave_noise
        with np.load('noise_moments.npz') as data:
            for name in wf.keys:
                same(wave_noise.price(name,data[name]),read('noise_results')[name])
        for cell in read('wave_contact').values():
            for rec in cell.values():
                a=np.asarray(rec['observed'])
                same(np.median(abs(a),axis=(1,2)),rec['median'])
                same(np.max(abs(a),axis=(1,2)),rec['worst'])
                same(abs(a[0]-a[1]-rec['predicted_radial_bias']).max(),rec['error'])
                assert rec['error']<1.e-6 and rec['worst'][2]<1.e-5
        if full:
            import wave_mesh, wave_flow, wave_volume, wave_block, stress_volume, wave_pairing
            for file,fn in [('mesh_results',wave_mesh.test),('flow_results',wave_flow.check),
                            ('volume_results',wave_volume.test),('block_results',wave_block.test),
                            ('volume_stress',stress_volume.probe),('pairing_results',wave_pairing.compare)]:
                same({name:fn(name) for name in wf.keys},read(file))
            print('Mesh, transport, volume moments and common-probe sensitivity verified.')
    print('Profile forecasts, paired energies, failed tests, exploratory fits and continuum moments verified.')

if __name__=='__main__':replay('--full' in sys.argv)
