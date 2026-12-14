#!/usr/bin/env python3
# SPDX-License-Identifier: Apache-2.0
"""Small, independent NumPy coalescence probe; no sampling or optimization.

Run from research/heg2d-rs50/neural, or pass absolute paths:
    python probe_same_spin_cusp.py --state refine_frozen.npz \
        --coefficients backflow_coefficients.json --out cusp-probe.json

The tested wave function is the frozen neural Jastrow, with optional fixed-feature
backflow readout. The probe fits log(abs(Psi)) - log(r) as two SAME-spin electrons
approach at fixed midpoint and direction. Here r is their fractional-cell
separation; slopes are converted to inverse bohr. This diagnoses a local cusp,
not a variational energy, energy error, or global quality metric. The state is
never changed. Two distance scales expose finite-distance/numerical sensitivity.
"""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

N = 26
M = 13
L = np.sqrt(N * np.pi) * 50.0
K = 2 * np.pi * np.array([(0, 1), (1, 0), (1, -1), (1, 1), (0, 2), (2, 0)])
SHELLS = (1, 2, 4, 5, 8, 9, 10, 13)
GINT = [(i, j) for i in range(-4, 5) for j in range(-4, 5)
        if i*i + j*j in SHELLS and (i > 0 or (i == 0 and j > 0))]
G = 2 * np.pi * np.asarray(GINT)
SH = np.array([SHELLS.index(i*i + j*j) for i, j in GINT])
SPIN = np.arange(N) < M
SAME = SPIN[:, None] == SPIN[None, :]
OFF = ~np.eye(N, dtype=bool)
UPPER = np.triu_indices(N, 1)
CENTERS = np.array([.18, .55, 1.05, 1.8, 3., 5.])
WIDTHS = np.array([.23, .34, .50, .75, 1.1, 1.6])
BETA = np.array([.35, 1., 2.8])
_rng = np.random.default_rng(637881)
FEATURE_W = _rng.normal(0, .7 / np.sqrt(12), (12, 8))
FEATURE_B = _rng.normal(0, .5, 8)


def cutoff(coefficients, t):
    value = np.zeros_like(t)
    for k in range(coefficients.shape[-1] - 1, -1, -1):
        value = value * t + coefficients[..., k]
    return np.where(t < 1, (t - 1)**3 * value, 0.)


def logabs(p, x, bc):
    """Independent vectorized implementation of the frozen model equations."""
    d = x[:, None, :] - x[None, :, :]
    dm = d - np.rint(d)
    t = 2 * np.sqrt(np.where(OFF, np.sum(dm * dm, axis=-1), 1.))
    u = cutoff(np.where(SAME[..., None], p['uc'][0], p['uc'][1]), t)
    eta = cutoff(np.where(SAME[..., None], p['ec'][0], p['ec'][1]), t)
    displacement = np.sum(np.where(OFF, eta, 0.)[..., None] * dm, axis=1)
    y = x + displacement
    value = np.sum(u[UPPER]) + .5 * p['p'][16] * np.sum(displacement**2)
    phases = x @ G.T
    cs, sn = np.cos(phases), np.sin(phases)
    spin_sign = np.where(SPIN, 1., -1.)[:, None]
    charge2 = cs.sum(0)**2 + sn.sum(0)**2
    spin2 = (spin_sign * cs).sum(0)**2 + (spin_sign * sn).sum(0)**2
    value += np.sum(p['p'][SH] * (charge2 - N))
    value += np.sum(p['p'][8 + SH] * (spin2 - N))

    s = N * np.sum(np.sin(np.pi * d)**2, axis=-1) / np.pi**2
    f = .5 * np.exp(-.5 * ((s[..., None] - CENTERS) / WIDTHS)**2)
    q = np.concatenate((np.sum(np.where((SAME & OFF)[..., None], f, 0.), axis=1),
                        np.sum(np.where((~SAME & OFF)[..., None], f, 0.), axis=1)), axis=1)
    value += np.sum(np.tanh(q @ p['w'] + p['bb']) @ p['a'])

    uv = np.sin(2 * np.pi * d) / (2 * np.pi)
    pair_vector = np.exp(-s[..., None] * BETA)[..., None] * uv[:, :, None, :]
    vectors = np.concatenate((
        np.sum(np.where((SAME & OFF)[..., None, None], pair_vector, 0.), axis=1),
        np.sum(np.where((~SAME & OFF)[..., None, None], pair_vector, 0.), axis=1)), axis=1)
    h = np.concatenate((np.ones((N, 1)), np.tanh(q @ FEATURE_W + FEATURE_B)), axis=1)
    y += np.sum(vectors * (h @ bc.T)[..., None], axis=1)
    for block in (y[:M], y[M:]):
        phase = block @ K.T
        matrix = np.concatenate((np.ones((M, 1)), np.cos(phase), np.sin(phase)), axis=1)
        sign, determinant_log = np.linalg.slogdet(matrix)
        if sign == 0:
            raise FloatingPointError('Exact determinant node encountered in probe')
        value += determinant_log
    return float(value)


def run_probe(p, bc):
    initial = np.random.default_rng(53129).random((N, 2))
    midpoint = np.array([.4, .4])
    rows = []
    for scale in (1., .5):
        radii = np.array([1., 1.5, 2., 3., 4.]) * 1e-5 * scale
        for angle in (0., np.pi/4, np.pi/2, 3*np.pi/4):
            direction = np.array([np.cos(angle), np.sin(angle)])
            row = {'distance_scale': scale, 'angle_radians': float(angle)}
            for name, coefficients in (('neural_reference', np.zeros((6, 9))),
                                       ('backflow_candidate', bc)):
                samples = []
                for radius in radii:
                    x = initial.copy()
                    x[0] = midpoint + .5 * radius * direction
                    x[1] = midpoint - .5 * radius * direction
                    samples.append(logabs(p, x, coefficients) - np.log(radius))
                fit = np.polynomial.polynomial.polyfit(radii, samples, 3)
                row[name + '_slope_inverse_bohr'] = float(fit[1] / L)
            rows.append(row)
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--state', type=Path, default=Path('refine_frozen.npz'))
    parser.add_argument('--coefficients', type=Path)
    parser.add_argument('--out', type=Path, default=Path('cusp-probe.json'))
    args = parser.parse_args()
    state_sha = hashlib.sha256(args.state.read_bytes()).hexdigest()
    with np.load(args.state, allow_pickle=False) as z:
        p = {k: np.asarray(z[k], dtype=np.float64) for k in ('uc', 'ec', 'p', 'w', 'bb', 'a')}
        bc = np.asarray(z['bc'], dtype=np.float64) if 'bc' in z else np.zeros((6, 9))
    coefficient_sha = None
    if args.coefficients:
        data = json.loads(args.coefficients.read_text())
        if data['base_sha256'] != state_sha:
            raise ValueError('Coefficient file refers to a different base checkpoint')
        bc = np.asarray(data['bc'], dtype=np.float64)
        coefficient_sha = hashlib.sha256(args.coefficients.read_bytes()).hexdigest()
    if bc.shape != (6, 9):
        raise ValueError('Expected backflow coefficient shape (6, 9)')
    result = {
        'instance': 'HEG2D/square_26_P_13_13_50',
        'state_sha256': state_sha,
        'coefficient_file_sha256': coefficient_sha,
        'configuration_seed': 53129,
        'same_spin_pair': [0, 1],
        'midpoint_fractional': [.4, .4],
        'radii_fractional': [1e-5, 1.5e-5, 2e-5, 3e-5, 4e-5],
        'fit': 'cubic fit of log(abs(Psi))-log(r), slope at r=0 divided by cell length',
        'pair_jastrow_radial_slopes_inverse_bohr': (2 * (3 * p['uc'][:, 0] - p['uc'][:, 1]) / L).tolist(),
        'original_eta_radial_derivatives_fractional': (2 * (3 * p['ec'][:, 0] - p['ec'][:, 1])).tolist(),
        'directional_slopes': run_probe(p, bc),
        'interpretation': ('The scalar same-spin pair Jastrow has slope 1/3, but the full '
                           'wavefunction need not: original eta_prime(0) is nonzero. '
                           'This local diagnostic does not invalidate the variational energy.'),
    }
    args.out.write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    main()
