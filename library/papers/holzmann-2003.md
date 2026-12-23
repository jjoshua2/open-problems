---
title: Backflow correlations for the electron gas and metallic hydrogen
authors: M. Holzmann, D. M. Ceperley, C. Pierleoni and K. Esler
year: 2003
link: https://doi.org/10.1103/PhysRevE.68.046707
code: none given
code_licence:
models: HEG3D, metallic hydrogen
systems: N 54 unpolarized, rs 1 5 10 20 (Table II); solid and liquid hydrogen at rs 1.31
energy_kind: variational, projected
comparable: partly: rydberg per electron, a cell we have not entered
read: part
experiments:
entries:
added: 2026-12-23, Claude
---

**Main result:** Derives backflow and the squared-gradient three-body term as the next step after the pair product, and gives parameter-free forms for both. They beat the optimised forms of [kwon-1998](kwon-1998.md) up to rs 10. Read from arXiv cond-mat/0304165.

**What we use it for:** The source of the forms behind our backflow and three-body fields: Eqs. (14) to (19), the long-range rules in Table I, and Eq. (25), which ties the three-body field to the backflow field.

**Watch out for:**

- **Sign.** The paper writes the amplitude as exp(-U), and Eq. (19) carries $-U+(\nabla W)^2$ in the exponent. So the square enters log psi with a **plus** sign. Our displacement cost has a minus sign because it is a different quantity.
- Eq. (17) defines the displacement as minus the gradient of Y.
- Eq. (25) is an estimate with a typical time $1/(\lambda k_F^2)$, not an identity. Eqs. (39) to (41) replace the square by a product of two different gradients.
- **The parameter-free three-body term fails at low density.** At rs 20 adding it raises the energy from -0.06372 to -0.06358 rydberg. Table II stops there, and most of our cells are at rs 20 or beyond.
- Table I holds for 3D. Long-range powers differ in 2D.
- Table II is in rydberg per electron.
