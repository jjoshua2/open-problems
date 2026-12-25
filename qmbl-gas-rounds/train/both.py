"""python both.py ALIKE.npz INSTANCE.json OUT.npz: a state trained with all spins alike as the state of a cell with both spins (same lattice, number of electrons and rs).
One determinant of all electrons, up and down in the same orbitals: psi is antisymmetric in all coordinates, hence also within each spin. It has total spin n/2, here with S_z = (N_up - N_dn)/2, and the same energy.

python both.py FOLDER INSTANCE.json FOLDER2 VERIFIER_PYTHON: the same for a finished folder of cell.py, with the verifier's run. As a function of the positions psi has not changed, so the run
takes the recorded positions of the first one, compares log|psi| with the recorded values and computes the local energies anew.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import glob
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def both(source, instance, out):
    z = dict(np.load(source))
    old, new = json.loads(str(z['instance'])), json.load(open(instance))
    a, b = old['params'], new['params']
    assert old['lattice'] == new['lattice'] and a['N_dn'] == 0 and a['N_up'] == b['N_up'] + b['N_dn'] and a['rs'] == b['rs'], (old, new)
    assert len(z['p_wave']) == 1 and len(z['p_u0']) == 1, 'not a state with spins alike'
    np.savez(out, **{**z, 'instance': json.dumps(new), 'p_wave': np.concatenate([z['p_wave']] * 2), 'p_joint': 1})


if __name__ == '__main__':
    source, instance, out = sys.argv[1:4]
    if not os.path.isdir(source):
        both(source, instance, out)
        sys.exit()
    f = os.path.join(source, 'ramped.npz')
    os.makedirs(out + '/score1.json.blocks', exist_ok=True)
    both(f if os.path.exists(f) else os.path.join(source, 'train.npz'), instance, out + '/train.npz')
    for name in [source + '/score1.json.blocks/burn_ck.npz', *glob.glob(source + '/score1.json.blocks/smp_*.npz')]:
        to = out + '/score1.json.blocks/' + os.path.basename(name)
        if not os.path.exists(to):
            os.link(name, to)
    n = json.load(open(source + '/score1.json'))
    verifier = os.path.join(os.environ.get('VERIFIER', '/home/user/verifier_src'), 'op_verify.py')
    for name, *cmd in (
        ('final', sys.executable, 'final.py', out + '/train.npz', out),
        ('logpsi', sys.argv[4], verifier, 'logpsi-check', '--instance-file', instance, '--state', f'jax:{HERE}/../state.py:build', '--params', out + '/params.npz', '--configs', out + '/cfg.npz'),
        ('score1', sys.argv[4], 'score.py', instance, out + '/params.npz', n['seed'], out + '/score1.json', n['n_samples']),
    ):
        with open(f'{out}/{name}.log', 'w') as log:
            subprocess.run([cmd[0], '-u', *map(str, cmd[1:])], cwd=HERE, stdout=log, stderr=subprocess.STDOUT, check=True)
    print(n['energy_per_site'], json.load(open(out + '/score1.json'))['energy_per_site'])
