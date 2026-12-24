"""python both.py ALIKE.npz INSTANCE.json OUT.npz: a state trained with all spins alike as the state of a cell with both spins (same lattice, number of electrons and rs).
One determinant of all electrons, up and down in the same orbitals: psi is antisymmetric in all coordinates, hence also within each spin. It has total spin n/2, here with S_z = (N_up - N_dn)/2, and the same energy.
Prepared by an AI system (Claude) for jjoshua2, not checked by a person."""

import json
import sys

import numpy as np

if __name__ == '__main__':
    z = dict(np.load(sys.argv[1]))
    old, new = json.loads(str(z['instance'])), json.load(open(sys.argv[2]))
    a, b = old['params'], new['params']
    assert old['lattice'] == new['lattice'] and a['N_dn'] == 0 and a['N_up'] == b['N_up'] + b['N_dn'] and a['rs'] == b['rs'], (old, new)
    assert len(z['p_wave']) == 1 and len(z['p_u0']) == 1, 'not a state with spins alike'
    np.savez(sys.argv[3], **{**z, 'instance': json.dumps(new), 'p_wave': np.concatenate([z['p_wave']] * 2), 'p_joint': 1})
