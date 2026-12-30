---
title: Exact finite Slater gas baseline for ordered distinct Fourier products
origin: ours
source:
models: HEG2D
status: derived
checked_how: Enumerated all four-particle configurations on 13 sites for seven products, including repeated and nonclosing waves, and evaluated the 21-electron free square
code: exchange-calibrated-shell-order
carries_to: HEG3D
carry_tried: no
experiments:
experiment_log: X-heg-window21
added: 2026-12-29, Codex
---

Consider a translation-invariant determinant with occupied momenta $F$. For a product $\prod_j \exp(i q_j x_{a_j})$ summed over ordered distinct particles, expand the determinant of the one-body projector. Each permutation contributes its sign times one factor per cycle. A cycle with nonzero total $q$ vanishes. Otherwise the factor counts $k\in F$ such that $k$ shifted by each successive partial sum of the wavevectors in cycle order is still in $F$. This follows by integrating each Fourier phase and enforcing momentum matching. For spin independent observables and independent spin determinants sum the cycle count over spin species separately for each cycle.

For a pair $q,-q$ with $q\ne0$ this gives $S_F(q)=1-|F\cap(F+q)|/N$. For two disjoint bonds choose the list $q,-q,p,-p$. Reversing either ordered bond leaves the sum unchanged, so an individual cosine product has the same expectation. Use all permutations, including the two transpositions, and divide by $(N)_4$ for a mean per ordered quadruple. The exchange baseline can change when an open shell is filled differently. Extension to 3D follows from the Fourier constraints.
