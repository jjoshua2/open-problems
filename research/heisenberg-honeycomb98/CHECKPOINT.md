# X-heisenberg-honeycomb98-vmc checkpoint, 2026-12-25 22:12 ET

Claim research-index 37ed7dd08. Status: open, no record.

## Target
Heisenberg/honeycomb-7x7_98_P: isSolved false, verifierSupport true.
QMBL listed variational -214.01909144 Pauli (-0.54596707 per site, S.S).
Merged upstream PR #59 LatticeViT with Marshall sign: -0.5460126295575988(8.8e-7) per site = -214.03695079 Pauli. That is the lower bar.

## Local energy and Marshall sign
entry/state.py of research/lattice-energy-factor multiplies det f(up, down) by (-1)^{sum of up-site indices}. Odd indices are sublattice B, so this is the Marshall sign.
With that convention, pair.cpp and the JAX entry agree with v1.14.3 connected-element local energies to 2.4e-7 Pauli. The bare determinant does not carry the Marshall sign, and its off-diagonal local energy has the opposite sign.

## Energies, own sampling, per site S.S unless noted
- Projected Fermi sea host: -0.52627(42), -0.52651(55).
- Translation-symmetric pair SR from that start: stayed at -0.5263.
- Switched local-energy factor on the Fermi sea, direct: -0.536772(254).
- Spin Jastrow on the Fermi sea: -0.53681(67) and -0.53604(74).
- Jastrow host times the factor, sampled from the dressed state:
  - t=0.22 seed 1: -0.54274(102), Pauli -212.752(398)
  - t=0.34 seeds 1 and 2: -0.54091(89) and -0.54152(99), Pauli -212.037(347) and -212.276(387)
  - t=0.45 seed 1: -0.53558(231), Pauli -209.949(905)
- Saved Marshall RBM (alpha 4, /workspace/hubbard/honeycomb/hc_heis.msgpack): -0.544775(26) and -0.544866(21) per site, Pauli -213.552(103) and -213.588(84). Above listed by about 0.45 Pauli.
- RBM times the factor, evaluated on host samples only (not the dressed distribution): best t=0.22, Pauli -213.949 +- 1.201, still above listed. A 4-configuration check was noisier and higher.

No state is more than 3 SE below -214.01909144, so no package and no op_verify. No pull request.

One earlier RBM dressing attempt evaluated too many configurations at once and was killed by the OOM killer at about 13.6 GB RSS. Later RBM runs stayed near 0.65-0.75 GB.

## 2026-12-25 22:28 ET
Direct dressed Marshall RBM at t = 0.22, two seeds, started from stored host samples, 6 chains.
Both runs stopped after burn sweep 2 of 3, with no measured dressed energy. Peak RSS printed by the runs: 797 MB.
Logs: rbm_direct_s1_t022.log, rbm_direct_s2_t022.log.
A reweighted cross-check started but produced no energy.
The one-sweep smoke from random starts was not thermalized (-208.41) and is not used.
t = 0.15 was not run.
No op_verify. No pull request.
