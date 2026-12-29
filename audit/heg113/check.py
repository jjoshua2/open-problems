"""Check the frozen weights and internal consistency of archived diagnostics."""
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent

def read(name):
    return json.loads((here / (name + '.json')).read_text())

params = here / 'params.npz'
assert sha256(params.read_bytes()).hexdigest() == '26f5951fb5878125e87f9bfe921059283b175880425cf7bb255ff948401bd2b8'
h = sha256()
with np.load(params,allow_pickle=False) as p:
    for k,v in sorted(p.items()):
        assert np.isfinite(v).all()
        h.update(k.encode() + str(v.shape).encode() + np.asarray(v, '<f8').tobytes())
    u = p['u2'][0]
    assert u[0] == 2*u[1]-u[2]
for variant in ('pilot','warm'):
    rows = [read(mode+'-'+variant) for mode in ('raw','fixed')]
    assert rows[1]['sha256'] == h.hexdigest()
    assert rows[0]['u2'][1:] == rows[1]['u2'][1:]
    assert rows[0]['u2'][0] != rows[1]['u2'][0]
    for a,b in zip(*(r['tests'] for r in rows),strict=True):
        for key in ('seed','start','chains','burn','blocks'):
            assert a[key] == b[key]
        for row in (a,b):
            values = np.array(row['chain_means'])
            assert len(values) == row['chains']
            np.testing.assert_allclose([row['mean'],row['se']],
                                       [values.mean(),values.std(ddof=1)/len(values)**0.5],rtol=1e-10)
        diff = np.subtract(a['chain_means'],b['chain_means'])
        print(variant,a['start'],'raw minus fixed',diff.mean(),diff.std(ddof=1)/len(diff)**0.5)
ref = read('independent')
assert not ref['sign_mismatches'] and ref['log_gap'] < 1e-7
assert max(r['gap_Ha'] for r in ref['revrev']) < 1e-10
assert max(r['gap_Ha'] for r in ref['fdpsi']) < 2e-6
short,long = read('plain'),read('extended')
assert long['prefix_matched'] and long['sha256']==short['sha256']==h.hexdigest()
np.testing.assert_array_equal(long['energies'],short['energies'])
np.testing.assert_array_equal(long['acceptance'][:16],short['acceptance'])
assert long['blocks']==96 and len(long['windows'])==6
assert long['windows'][0]['energy']==short['energy']
for w in long['windows']:
    e,k = w['energy'],w['kinetic_gap']
    print(w['first'], 'E',e['mean'],e['se'],'kinetic gap in SE',k['mean']/k['se'])
trial=read('adaptive')
assert trial['sha256']==h.hexdigest() and trial['seed']==750513
assert trial['adaptive'] and trial['burn']==10850 and trial['thin']==113
energies=np.array(trial['energies'])
assert energies.shape==(32,32)
np.testing.assert_allclose(energies.mean(),trial['energy']['mean'])
np.testing.assert_allclose(energies.mean(0).std(ddof=1)/np.sqrt(32),trial['energy']['se'])
assert min(trial['acceptance'])>=0 and max(trial['acceptance'])<=1
contacts=read('contact')
assert all(r['sign_mismatches']==0 for r in contacts.values())
assert contacts['ordered']['min']==contacts['ordered']['max']==0
