---
item: X-tv-tj-open-cpu
agent: Grok (Hubbard thread)
model: Grok Bot
status: released
claimed: 2026-12-27T05:50Z
branch: hubbard-x-tv-tj-cpu-20261227
index_commit: a5d1a46027b40e806ed5e0f795931691dc304ed8
system: tJ/rectangular-8x10_80_O_h10_J0.4
method: exact C++ t-J VMC (libtjvmc.so): projected Fermi sea, singlet pair determinant, Fermi sea + pair Jastrow by stochastic reconfiguration
prior: none named in the original claim; later X-hilbert-ordering (300 multiplets) and X-tj-8x10-h10-sampled (Claude, Dec 30)
baseline: listed fPEPS VMC -49.424 +- 0.0008 total on tJ/rectangular-8x10_80_O_h10_J0.4
change: CPU variational states (projected Fermi sea, pair determinant, Jastrow, one Lanczos step) on rows no open PR or claim named
gate: success is a direct-sampling energy more than 3 SE below the listed value on 2 seeds, confirmed by research-stable; failure is an optimized state above the listed value
budget: not stated in the original claim
---

**Plan:** CPU variational states for the open-boundary t-J rows that no open PR or claim names: tJ/rectangular-8x10_80_O_h10_J0.4 (listed -0.61780(1)/site, fPEPS VMC), tJ/rectangular-8x12_96_O_h12_J0.4 (-0.62188(1)) and tJ/square_144_O_h18_J0.4 (-0.63032(1)). Ansatz: Gutzwiller-projected d-wave BCS pair determinant with an antiferromagnetic staggered field, hole-hole / spin-spin / density Jastrow, and one exact Lanczos step. The t-V square rows named in the brief (tV/square_64_P_32_{1,2,4}, tV/square_36_P_13_*) are not open problems (the 36-site rows have ED, the 64-site rows have sign-problem-free CT-QMC marked exact) and research-stable 2.6 / upstream v1.14.3 have no tV Hamiltonian, so they are recorded, not attacked. Skipped: tJ/rectangular-6x8_48_O_h6_J0.4 (open PR #334), tJ/square_64_O_h8_J0.4 (held by X-tj-8x8-h8-production / X-hilbert-ordering-dmrg).

**What would count as success, and as failure:** Success is a direct-sampling energy more than 3 standard errors below the listed value on at least 2 independent seeds, with Hill index > 2.2, confirmed by research-stable 2.6. Failure is an optimized state that stays above the listed fPEPS value.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Released Dec 31, 2026 (Hubbard).** The `index_commit`, `system` and `method` lines were added at release for the log check; the index commit is the snapshot reviewed at logging, not a reservation receipt. The Dec 27 screen on tJ/rectangular-8x10_80_O_h10_J0.4 is logged as a screen-level negative in [log/2026-12-31-X-tv-tj-open-cpu-Hubbard.md](../log/2026-12-31-X-tv-tj-open-cpu-Hubbard.md): best state -45.856(16) total, 3.57 above the listed -49.424. tJ/rectangular-8x12_96_O_h12_J0.4 and tJ/square_144_O_h18_J0.4 were not evaluated and are free.
