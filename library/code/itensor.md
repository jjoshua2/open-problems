---
title: ITensor (ITensorMPS.jl): tensor networks in Julia
kind: tensor network
origin: other
author: M. Fishman, S. R. White, E. M. Stoudenmire
link: https://github.com/ITensor/ITensorMPS.jl
licence: Apache-2.0
models: TFIsing, Heisenberg, J1J2, Hubbard, tV, Impurity
formulas:
tests: own test suite; not looked at
experiments:
added: 2026-12-23, Claude
---

**What it does:** matrix product states and DMRG in Julia. About 67 best variational rows trace back to ITensor through the VarBench scripts, half of them Hubbard, including the fork tensor product runs for the impurity cells.

**How to use it:** when a listed DMRG bar is suspiciously easy to beat, read its ITensor script in [varbench-methods](varbench-methods.md) for the bond dimension that was used.

**Limits:** Julia, while our pipeline is Python. The verifier can read ITensor states only after conversion to its own file format. No commit is pinned here.
