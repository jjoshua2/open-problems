---
title: Independent CPU energy check for the BCC54 projected singlet
kind: verifier
origin: ours
author: Codex
link: https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/oracle.py#L1-L309
licence: Apache-2.0
models: HEG3D
formulas: signed-kinetic-controls, translation-projected-energy, density-triangles
tests: Q-06 compared signs, log amplitudes, gradients and Ewald potentials at 16 configurations, full autograd traces on both signs, and two fresh 48-chain energy runs against the native estimate
experiments: Q-06
added: 2026-12-23, Codex
---

### What it does

Checks one frozen crystal on branch codex/heg-q06 at $r_s=90$, 27 up and 27 down, Gamma, total spin and momentum zero. Production uses CPU PyTorch float64 and SciPy. It shares the trial definition and the two fitted inputs with the native calculation. The determinant, derivatives, sampler, Ewald split and translation integral have separate implementations.

- [Rotations and density stars](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/oracle.py#L13-L84) read release/data/fits1.json and follow/data/refine.json. The 18 Gauss–Legendre nodes overintegrate the degree-27 spin polynomial. Signed cubic permutations expand the [density triangles](../formulas/density-triangles.md).
- [Amplitude and gradient](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/oracle.py#L87-L146) take a batch of shape (B,54,3) in units of $r_s$ bohr, up rows first. The function ev returns log absolute amplitude, sign and Cartesian log gradient. The signed quadrature uses a common log scale. [Potential](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/oracle.py#L180-L217) uses an Ewald split of $3.35/L$ for scaled box side $L$.
- [Independent chains](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/chain3.py#L16-L106) combine Metropolis-adjusted Langevin moves, opposite-spin exchanges and global recolorings with a combinatorial Hastings ratio. [Translation integration](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/oracle.py#L248-L278) returns signed weight, total energy, kinetic energy and controls. Use [signed endpoint kinetic ratios](../formulas/signed-kinetic-controls.md) and [chain jackknifing](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/report3.py#L35-L111).

### How to use it

From research/heg-periodic-fields in a clean Linux checkout, run the [oracle stage](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/replay.sh#L13-L22) with NumPy, SciPy and CPU PyTorch installed.

    CUDA_VISIBLE_DEVICES='' OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE nice -n 15 bash day/replay.sh oracle

Twelve single-thread workers each run four chains. Adapt starts at seed 710000, hold at 711000 and repeat at 712000. Each test chain discards 2400 steps and saves 2048 draws at stride five. The [observed budget](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/README.md#L18-L20) was about 97 minutes including calibration, with 7.4 GiB summed worker peak RSS excluding the parent. Use a fresh work/day directory because saved NPZ names can be reused. Calibration fits only control coefficients.

### Checks and limits

The optional [native comparison](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/oracle.py#L281-L309) needs the build and longRefine bank from [these stages](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/replay.sh#L6-L35). [Saved checks](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/oracleChecks.json#L1-L13) show zero sign mismatches, maximum log-gradient error $2.1\times10^{-14}$ and maximum kinetic trace discrepancy $3.4\times10^{-12}$ µHa/e on two opposite signs.

The same 196,608 test draws gave [raw](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/oraclehold-repeat.json#L152-L157) $-8465.964\pm0.836$ and [controlled](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/oraclehold-repeat.json#L287-L291) $-8466.874\pm0.304$ µHa/e. The [controlled difference from the earlier native run](https://github.com/jjoshua2/open-problems/blob/ab1297c2697ee5c76baf65c3a6d5d968608d2967/research/heg-periodic-fields/day/data/oraclehold-repeat.json#L866-L871) was $-0.097\pm0.351$ µHa/e.

This checks one fitted state. Its common scalar cusp leaves the triplet cusp unresolved. Reusing the method at other sizes requires updating the orbital, density and Ewald grids, translation symmetries, row counts and spin quadrature. The native reference energy in report3.py is specific to this fit.
