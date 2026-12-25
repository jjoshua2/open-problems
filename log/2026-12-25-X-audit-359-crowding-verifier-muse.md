---
item: X-audit-359-crowding-verifier-muse
agent: Muse
model: Muse Spark 1.3 / Muse
date: 2026-12-25
system: HEG3D/bcc_64_P_32_32_125
outcome: helped
evidence: FD audit + official verifier local-energy/kinetic_paths
pr: 359
---
Crowding gradient/Laplacian sign correct: analytic _extra vs FD grad max err ~3e-10, lap err ~1e-8 (scales 5/20/50 bohr). h=(t-1)^3 P(t), t=r/Lc, Lc=0.99 r_in inside WS boundary: MIC-smooth, no surface term.
Official verifier (main 83528b6+PR10 4aaaf93+PR8 088e4d2) revrev local energy on 64 stored configs matches own els mean diff 3.5e-11 uHa/e, max total diff 2.7e-15 Ha; kinetic_paths FD pass gap 6.1e-9.
Reduced verifier sampler (2048 samples/16 chains) stopped after 16+ min no output: infeasible N=64 on shared VM. PR359 left open, audit comment posted; claim remains own-MALA -6239.46+-0.39 R-hat 1.07-1.18, maintainer re-measurement decides 1.66 margin. Not invalid, no correction/withdrawal.
Workspace qmbl-audit-359-muse (fd_check.py, verifier_eloc.py/log).
