# X-heisenberg-honeycomb98-vmc checkpoint

Claim: research-index 37ed7dd08.

Target Heisenberg/honeycomb-7x7_98_P: !isSolved, verifier supported.
QMBL listed variational -214.01909144 Pauli (-0.54596707 / site S.S).
Merged PR #59 LatticeViT -0.5460126295575988 / site = -214.03695079 Pauli is lower, so the record bar is -214.03695079.

Local energy: entry/state.py multiplies det f(up, down) by (-1)^{sum of up-site indices}, which is the Marshall sign because odd site indices are sublattice B. With that convention, pair.cpp and the JAX entry agree with the v1.14.3 connected-element local energy to 2.4e-7 Pauli on random configurations. The bare determinant does not carry the Marshall sign.

Projected Fermi sea host: -0.52627(42) and -0.52651(55) per site.
Translation-symmetric pair SR from that start did not improve it (stayed -0.5263).
Switched local-energy factor on the Fermi sea: direct -0.536772(254) per site.
Spin Jastrow on the Fermi sea, 190 SR steps: independent eval -0.53681(67) and -0.53604(74) per site.
Dressed local energies on host samples at t=0.38: -0.54917(100) and -0.54949(119) per site, but those are not samples of the dressed state.
Direct dressed sampling at t=0.34 is running (seeds 1 and 2).
