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

## Update 20:52 ET Dec 26

An out-of-memory event around 20:13 ET killed the three Slater-Jastrow SR jobs. They were restarted from saved checkpoints (r8/sr_af2_saved.bin, r10/sr_af_saved.bin, r10/sr_st_saved.bin).

Two-seed evaluations of those saved checkpoints (38,400 samples each, seeds 101 and 202):
- 8x16_O_60: -0.550751(284), -0.551023(229); listed -0.60188.
- 10x16_O_70 stripe start: -0.652921(194), -0.652869(211); listed -0.71626.
- 10x16_O_70 AF start: -0.638624(149), -0.638785(159).

Geminal (projected BCS / pairing geminal) code in gem.cpp. Inverse recomputed after every accepted move. Checks on 2x4: converted Slater-Jastrow reproduced (-0.697307(165) vs -0.696648(225)); derivatives match finite differences to 1e-9. Geminal SR on 2x4 reached about -0.703 in noisy batches, vs exact ground state -0.718758. d-wave BdG initialization on 2x4 has configurations whose single hops all lead to nodes, so chains get stuck; start geminals from converted Slater states instead.

One-step Lanczos multiplier psi*(1 + alpha*E_loc) in vmc.cpp mode `lanczos`. Exact check on 2x4: alpha -0.1 gives -0.703920(284) vs exact -0.704617; alpha -0.2 gives -0.706180(294) vs exact -0.706048. The base state is -0.696952. On 8x16 a short run was not thermalized (alpha 0 gave -0.459); longer runs are pending.
