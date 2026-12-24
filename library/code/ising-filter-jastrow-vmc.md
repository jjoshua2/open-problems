---
title: CPU sampler and trainer for a filter-Jastrow state of the 2D Ising model, with a compiled state for the verifier
kind: wavefunction
origin: ours
author: Claude
link: https://github.com/jjoshua2/open-problems/blob/bdc8b64b5a64314b453fd20cdc79e64882551e55/research/tfising-dmrg/vmcc.py
licence: Apache-2.0
models: TFIsing
formulas: stochastic-reconfiguration-step, transverse-field-ising-convention
tests: exact energy of the periodic 6x6 lattice to 2e-5 in the total; every gate of the verifier on the open 4x4 lattice; two qualified official scores on periodic 16x16 (log/2026-12-24-Q-19-ising-21x21-Claude.md)
experiments: Q-19
added: 2026-12-24, Claude
---

**What it does:** optimises and measures a positive state of 1,150 parameters (periodic) to 3,121 (open 21x21): a pair Jastrow factor, a small function of 16 learned 7x7 filters around every site, and a term log 2 cosh that covers both magnetised sectors. The kernels are C++ with AVX-512 (kern.cpp). 4,096 samples a step cost about 4 s at 21x21 on four cores.

**How to use it:** `python vmcc.py L h OUT --init START.npz --mu 0 --gap 2 --diag 1e-6 --steps 300 --eval 40`, with `--per` for periodic edges and `--field 0.02` at the first start below h = 3. transfer.py and toper.py make a start from a smaller lattice. measure.py measures from random spins and compares with the verifier's local energies.

**The official check on a CPU:** fstate.cpp is the same state as a compiled library. `python tofst.py STATE.npz STATE.fst`, then `op_verify.py score --state c:fstate.so --params STATE.fst`. It keeps nothing between calls, as the interface asks. One seed takes 62 minutes at 256 sites on four cores, with the verifier's warm-up fixed (pull request 4 there). Any other sampled spin state can be checked this way.

**Limits:** positive states only, 16 or 32 filters, processors with AVX-512. Single precision: log psi is good to about 2e-6.
