---
title: Testing the size of a triples correction relative to pair excitations
origin: ours
source: 
models: HEG2D, HEG3D
status: derived
checked_how: Codex, 2027-01-01 UTC. Two determinant controls, six initial cells and a preregistered four-cell extension
code:
experiments:
carries_to:
carry_tried: yes
added: 2027-01-01, Codex
---

Start from a closed free shell. Let B be the magnitude of the second-order doubles correction per electron and T the magnitude of the isolated fourth-order path through triples. With t the first-order doubles amplitudes over unique excitations, compare $R=T/B$ and $R/(\sum |t|^2/N)$. The second cancels the formal $r_s^2$ dependence at fixed shell.

The [frozen large-shell implementation](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/gas/holdout.cpp) and [paired results](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/gas/pairs.csv) reject a universal dimensional ordering after normalization. At equal N = 114 the adjusted ordering depends on the cutoff. These diagnostics omit other fourth-order channels and trained-state relaxation.

[Derivation and replay](https://github.com/jjoshua2/open-problems/blob/06e76c196849ae88957826b4467393e36830043b/research/five-physics-tests/gas/README.md) · [X-gas-triples-shells](../../log/2027-01-01-X-gas-triples-shells-Codex.md)
