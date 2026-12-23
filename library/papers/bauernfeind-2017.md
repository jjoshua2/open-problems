---
title: Fork tensor-product states: efficient multiorbital real-time DMFT solver
authors: D. Bauernfeind, M. Zingl, R. Triebl, M. Aichhorn, H. G. Evertz
year: 2017
link: https://doi.org/10.1103/PhysRevX.7.031013 (read as https://arxiv.org/abs/1612.05587)
code: none given; built on ITensor
code_licence:
models: Impurity
systems: three- and five-orbital Kanamori impurity models with 9 to 109 bath sites per orbital and spin
energy_kind: none
comparable: no: it lists no ground-state energy of an impurity instance
read: part
experiments: E-141, E-144, F-135
entries:
added: 2026-12-23, Claude
---

**Main result:** a tensor network in which each orbital and spin has its own chain of bath sites, joined at the impurity. Bath states of different orbitals no longer pass through one another, so the largest bond stays small compared with one long chain. The authors use it for real-time spectra of SrVO3.

**What we use it for:** it is the method behind the VarBench impurity values that our entries compare with. It also explains our own finding that ordering matters. Our single chain carries all impurity-bath entanglement through its first few bonds, and needed bond dimension 1200 to 1600 where VarBench's fork used 350.

**Watch out for:**
- Don't cite this paper for an energy. The numbers come from [wu-2024](wu-2024.md).
- The paper finds 9 bath sites per orbital too few for its physics. The 9-site instances are benchmarks, not converged materials calculations.
- Read here through a text extraction, so equation-level details are unchecked.
