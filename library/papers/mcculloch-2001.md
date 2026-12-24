---
title: Density matrix renormalization group and the two-dimensional t-J model
authors: I. P. McCulloch, A. R. Bishop, M. Gulacsi
year: 2001
link: https://arxiv.org/abs/cond-mat/0103096
code: none given
code_licence:
models: tJ
systems: cylinders 6 sites around and 16, 18, 20 or 24 along; 6, 8 and 12 holes; J=0.35
energy_kind: variational, extrapolated
comparable: yes for tJ/rectangular-6x16_96_PO_h8_J0.35 (same size, boundaries, holes, J and -n n/4 term; the paper gives totals)
read: full
experiments: Q-19
entries:
added: 2026-12-24, Claude
---

**Main result:** Early DMRG with full spin symmetry. On the 6x16 cylinder with 8 holes the total energy is -52.520 with 1,200 multiplets, and -52.65(5) when extrapolated to zero truncation error. The ground state has two stripes of four holes each.

**Energies against the listed ones:**

| cell | theirs | listed | difference |
|---|---:|---:|---:|
| tJ/rectangular-6x16_96_PO_h8_J0.35, 1,200 multiplets | -0.5470833 | -0.5470833 | 0, this is the source |
| same, extrapolated | -0.5484(5) | -0.5470833 | -0.0014 |

**What we use it for:**

- A ladder to check our own run against, as totals: -52.284 at 500 multiplets, -52.463 at 800, -52.520 at 1,200. White and Scalapino (arXiv cond-mat/9907243, whose text we read for this) had -52.279 with 1,000 ordinary states.
- **The trap on this cell.** If the bond dimension grows too fast, the run settles in a three-stripe state. More sweeps at 500 multiplets don't cure it; the state only moved to two stripes at 800. So start with two stripes of four holes, or compare both starts.
- White and Scalapino put all 8 holes in the two middle columns and watched them split into two stripes that drift apart. They placed no pinning field. That is a second recipe for a good start.
- The room is about 0.25% of the energy, and the authors' own error bar on it is a third of that.

**On our CPUs:** Yes. In 2001 this was done with 1,200 multiplets. The open question is ours: the verifier admits only about 900 multiplets by exact contraction. If a modern, better-ordered 900-multiplet state doesn't beat a 2001 state with 1,200, the entry needs another scoring route (see SUMMARY.md).

**Watch out for:**

- We did not find how many sweeps were made at 1,200. A 2001 run may be under-converged, which would help us (our inference).
- With 6 holes the paper finds one full and one half-filled stripe, so stripe filling depends on the hole count.
