---
title: DMRG for the 2D Ising model in the parity basis, rotated back to the verifier basis
kind: tensor network
origin: ours
author: Devin
link: https://github.com/jjoshua2/qmbl-artifacts/blob/87ccc0f038401cf7293b89d6db25f37a2c5861d3/lattice-dmrg/tfising_dmrg_runner.py
licence: Apache-2.0 stated in our entries, no licence file in the repository
models: TFIsing
formulas: transverse-field-ising-convention, mps-energy-and-truncation-error
tests: two exact verifier scores per entry, PRs 160 to 164; not rerun here (TeNPy not installed)
experiments: E-137
added: 2026-12-23, Claude
---

**What it does:** solves $-\sum XX-h\sum Z$ with the parity conserved, along a snake through the lattice, then applies a Hadamard to every site. That gives the verifier's $-\sum ZZ-h\sum X$ exactly, at the same bond dimension.

**How to use it:** `QMBL_VERIFIER=... python tfising_dmrg_runner.py --instance-file F --chi 384 --sweeps 10 --out-h5 s.h5 --summary-json s.json`. It ends by contracting the file with the verifier's own code.

**Limits:** square cells only. The bond dimension needed grows exponentially with the width near the transition at h about 3.04. No run at a second bond dimension is recorded for the five entries, so their distance to the exact energy is unknown.
