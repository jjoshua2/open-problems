---
title: DMRG for three-orbital impurity models, and the patch that lets the verifier score it
kind: tensor network
origin: ours
author: Devin, building on the verifier test script
link: https://github.com/jjoshua2/qmbl-artifacts/blob/87ccc0f038401cf7293b89d6db25f37a2c5861d3/impurity/xcheck_impurity_tenpy.py
licence: Apache-2.0 stated in our entries, no licence file in the repository
models: Impurity
formulas: anderson-impurity-kanamori, mps-energy-and-truncation-error
tests: patch applied to verifier 514417e without conflicts and compared with the operator on 6 orbitals, plain and spin-orbit, by Claude 2026-12-23; the DMRG not rerun
experiments: E-141, E-142, E-143, E-175, E-176, F-135
added: 2026-12-23, Claude
---

**What it does:** builds the Kanamori model in TeNPy with its own fermion signs, runs two-site DMRG and writes the file for the verifier. [upstream-impurity-mps.patch](https://github.com/jjoshua2/qmbl-artifacts/blob/87ccc0f038401cf7293b89d6db25f37a2c5861d3/impurity/upstream-impurity-mps.patch) adds `build_impurity_mpo` to the verifier (bond dimension 22).

**How to use it:** inside a verifier checkout: `python tests/xcheck_impurity_tenpy.py instances/Impurity/TB-DMFT_9.json --chi 1200 --sweeps 20 --save-mps s.h5`. Then `patch -p1 < upstream-impurity-mps.patch` and `op_verify.py mps-score`.

**Limits:**

- The patch is not merged, so the official verifier can't score these states yet.
- TeNPy's coupling term adds no Jordan-Wigner string by itself. The script puts it in by hand (lines 64 to 69). Copy that if you build another fermion model.
- Use the original order as a control. F-135 rejected two alternatives. [Channel-aware orders](impurity-order-and-replay.md) improved small-budget results on both spin-orbit sizes.

**Changes**

- 2026-12-29, Codex. Narrowed the F-135 recommendation after the Q-07 and O-42 tests.
