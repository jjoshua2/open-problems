---
title: Block parity and a real variational subspace for spin-orbit impurities
origin: ours
source:
models: Impurity
status: derived
checked_how: Codex 2026-12-29, enumerated six-orbital Fock transitions, measured checkpoint 84 and evaluated both bath sizes with the original complex Hamiltonian
code: impurity-order-and-replay
experiments: Q-07, O-42
carries_to: Hubbard
carry_tried: no
added: 2026-12-29, Codex
---

## The exact symmetry

Let $N_1$ count particles in block ud_1, including the bath. The one-body matrix is block diagonal. Density interactions and pair hops preserve each block population. With the [orbital 0 role swap](anderson-impurity-kanamori.md), a spin flip changes $N_1$ by $0$ or $\pm2$. Thus $[H,(-1)^{N_1}]=0$. The other block's parity follows from total charge. Constraining $N_1$ itself removes valid terms. In [entry 84](../../research/impurity-soc-oracle/soc.json) the even parity expectation is 0.999999999996 while $\langle(N_1-18)^2\rangle=0.0850$.

## The variational approximation

Let $D$ multiply each **occupied mode** of zero-based impurity orbital 1 and its associated bath by $i$ in both blocks. Set $H'=D^\dagger H D=A+iB$ with $A$ real symmetric and $B$ real antisymmetric. Pair hops touching orbital 1 reverse sign. For any real vector $x$, $x^T A x=(Dx)^\dagger H (Dx)$. Optimize on $A$, then restore $D$ on the exported state and contract the original $H$. This need not attain the unrestricted optimum.

For a normalized state $\psi=D(x+iy)$ with $x,y$ real and $G=D^2$, the difference between its energy and the norm-weighted mean of the two real-component energies is

$$
\langle\psi|(H-GH^*G)/2|\psi\rangle = -2x^T B y.
$$

Here star denotes entrywise conjugation. The measured difference on entry 84 is −2.05e−12 in total energy units. At least one nonzero component achieves the average or better. Its bond dimension may be larger. The one-body residue reaches 6.30e−7, so this is an approximation on a particular state. No exact reality or ground-state gap follows.

See the [state probe](https://github.com/jjoshua2/verifier/blob/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/experiments/impurity/soc_probe.py) and [solver](https://github.com/jjoshua2/verifier/blob/dc29fa01fd5a7baf1dd06d52b6b258d9a7cb58d2/tests/xcheck_impurity_tenpy.py). Our inference for multiorbital Hubbard models is to count block-number changes term by term. Single-particle mixing of the two blocks can break parity. Test the phase choice again for each model.
