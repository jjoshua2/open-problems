"""Validate the archived 113 own measurements. No JAX or training engine needed."""
import hashlib
import json
from pathlib import Path

import numpy as np

A = Path(__file__).parent


def read(name):
    return json.loads((A/name).read_text())


def main():
    assert hashlib.sha256((A/'params.npz').read_bytes()).hexdigest() == (
        '26f5951fb5878125e87f9bfe921059283b175880425cf7bb255ff948401bd2b8')
    measurement = read('measurement.json')
    assert measurement['evidence']=='own sampling' and measurement['samples']==131072
    runs = measurement['runs']
    values, errors = [], []
    for j,(name,r) in enumerate(zip(('ordered','uniform'),runs,strict=True)):
        assert r['seed']==7511301+j and r['start']==name
        assert r['chains']==128 and r['samples']==65536
        energy=np.load(A/(name+'.npz'),allow_pickle=False)['energies']
        assert energy.shape==(128,512) and np.isfinite(energy).all()
        mu = energy.mean(1)
        err = mu.std(ddof=1)/np.sqrt(len(mu))
        np.testing.assert_allclose(mu,np.asarray(r['per_chain'])[:,0],rtol=0,atol=1e-9)
        np.testing.assert_allclose([mu.mean(),err,energy.min(),energy.max()],
            [r['energy'][k] for k in ('mean','se','low','high')],rtol=0,atol=1e-9)
        np.testing.assert_allclose(energy.reshape(128,8,64).mean((0,2)),
                                   np.array(r['windows'])[:,0],rtol=0,atol=1e-9)
        np.testing.assert_allclose(np.sort(energy.ravel())[656:].mean(),
                                   r['sensitivity']['omit_lowest_percent'],rtol=0,atol=1e-9)
        assert r['kinetic_estimators']['pass'] and r['upstream_stats']['status']!='fail'
        warn = [g['name'] for g in r['upstream_stats']['gates'] if g['status']!='pass']
        print(name,mu.mean(),err,'nominal chain SE, diagnostics',warn)
        values.append(mu.mean())
        errors.append(err)
    mean = np.mean(values)
    se = np.hypot(*errors)/2
    z = abs(values[0]-values[1])/np.hypot(*errors)
    np.testing.assert_allclose([mean,se,z],[measurement['mean'],measurement['se'],
        measurement['starts_z']['energy']],rtol=1e-8,atol=1e-9)
    for name,n in [('preflight-check.json',128),('retained-check.json',16)]:
        r=read(name)
        assert r['pass'] and r['n']==n and r['framework']=='jax'
    for row in read('cross-build.json'):
        assert row['n']==136 and row['sign_mismatches']==0 and row['max_energy']<1e-4
    print('Own mean',mean,'nominal chain SE',se,'start difference',z,'nominal SE')
    print('Official verification requires the two organizer measurements.')


if __name__=='__main__':
    main()
