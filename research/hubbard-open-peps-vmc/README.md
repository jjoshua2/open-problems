# Open-boundary 2D Hubbard, Slater-Jastrow CPU VMC (X-hubbard-open-peps-vmc)

Research only. No verifier score yet, no upstream PR.

`vmc.cpp` (g++ -O3 -std=c++17): modes `mf`, `eval`, `check`, `sr`, `locdump`, `histdump`.
State: exp(J) det(up) det(dn), J = g * doublons + 1/2 n.Vc.n + 1/2 s.Vs.s, spin-dependent real orbitals.
Sampler: Metropolis, one uniformly random bond and spin per proposal; an impossible hop is a rejection (redrawing until a possible hop biased the distribution, fixed).

Checks on open 2x4, 3+3, U=8:
- local energy and hop ratios agree with an independent Python evaluation to 1e-12.
- sampled energy -0.518983 vs exact enumeration -0.519039 (Gutzwiller only); with random Jastrow -0.472246(23) vs exact -0.472245.
- SR from the AF Slater state: -0.69665(22) per site; exact ground state -0.718758.

Targets (listed variational, per site): rectangular-8x16_128_O_60_8 -0.60188 (simple update D=28; SU(2) DMRG extrapolation -0.604264), rectangular-10x16_160_O_70_8 -0.71626 (simple update D=18, vertical stripe).
Progress at 20:05 ET Dec 26: see logs. Training energies are noisy SR-batch estimates, not evaluations.
