---
title: Evidence for a Z2 Dirac spin liquid in the generalized Shastry-Sutherland model
authors: A. Maity, F. Ferrari, S. Capponi, K. Penc, J. Potten, T. Mueller, A. Feuerpfeil, R. Thomale, J. Y. Lee, R. Samajdar, Y. Iqbal
year: 2025
link: https://arxiv.org/abs/2501.00096
code: none given
code_licence: 
models: ShastrySutherland
systems: periodic L = 6 to 14 at J = 0.8 with zero, one and two Lanczos steps; pair functions up to L = 60
energy_kind: variational, extrapolated
comparable: yes: S.S per site in units of the dimer coupling, periodic
read: part
experiments:
entries: 
added: 2026-12-24, Claude
---

**Main result:** A projected pair state with six numbers, the Z2 Dirac spin liquid, has the lowest energy of all symmetric states of its kind at J = 0.8. With two Lanczos steps it extrapolates to nearly the same energy as the transformer.

**What we use it for:** It is the direct forecast for our own method, a projected fermion state times a second-order factor, at J = 0.8.

| L | No step | One step | Two steps |
|---|---:|---:|---:|
| 10 | -0.4375346(6) | -0.4454888(6) | -0.447838(3) |
| 12 | -0.4373669(5) | -0.444746(1) | -0.447279(4) |
| 14 | -0.4372820(6) | -0.444144(1) | -0.446776(4) |

**Watch out for:**
- The gain of one step falls from 0.0091 per site at L = 6 to 0.0069 at L = 14.
- Letting all 65 pair distances vary on 14x14 gains only 4.6e-4, so a better pair function alone does not close the gap.
- The extrapolation from these states alone is off on large sizes (it goes the wrong way from L = 12 to 14).

**Energies against the listed ones:**

| Cell | Theirs, two steps | Listed | Difference |
|---|---:|---:|---:|
| 10x10, J = 0.8 | -0.447838(3) | -0.449342(4) | +1.5e-3, above |
| 12x12, J = 0.8 | -0.447279(4) | -0.449078 | +1.8e-3, above |
| 14x14, J = 0.8 | -0.446776(4) | -0.448929 | +2.2e-3, above |

**On our CPUs:** The states are cheap enough for us. But two Lanczos steps are 1.5e-3 to 2.2e-3 short, while on the 14x14 triangular cell our factor ended only 1.8e-4 below a published state with two steps. **Our inference: don't run plain projected pair states with the factor at J = 0.8 for L up to 14.** This says nothing about J = 0.7, where our factor state already works.

**Read:** abstract, variational tables, sections on extrapolation and on longer-range amplitudes; not the symmetry classification.
