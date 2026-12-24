---
title: Single-particle energy renormalization limits coupled-cluster theory for metals
authors: M.-F. Chen, Joonho Lee
year: 2026
link: https://arxiv.org/abs/2612.37226
code: data at github.com/Nemo0921/SPE_renorm_limits_CC_data
code_licence: 
models: HEG3D
systems: bulk limit, rs 1 to 5
energy_kind: extrapolated
comparable: no, bulk limit
read: part
experiments: 
entries: 
added: 2026-12-24, Claude
---

**Main result:** Coupled cluster with single and double excitations loses correlation in metals because one group of its terms shifts the one-electron energies and opens a false gap. This breaks the long-range screening. The bulk correlation energy at rs 5 is −21.86 mHa per electron with that method against −28.53 from diffusion Monte Carlo. With screened triples it is −28.35. A cheap series of ring terms with bare energies, plus third-order terms, does better than the full doubles method.

**What we use it for:** When we write the pair amplitudes of a start state from theory, they should come from ring amplitudes with bare Hartree–Fock energies, and not from converged doubles amplitudes (inference). The latter are too weak at long wavelength in larger cells. It also warns us that our "triples scaled" references for 54 electrons may shift with size if the scaling was fixed at 14 electrons.

**Watch out for:** A cell of 14 or 54 electrons has a real gap, so the failure is weaker there than in the bulk. The paper gives energies and no trial state.

**Energies against the listed ones:** No cell matches, because the energies are for the infinite system.

**On our CPUs:** Yes, as one idea. Ring amplitudes for 54 electrons take minutes on one core (our estimate).

**Read:** main text in full, supplement not opened.
