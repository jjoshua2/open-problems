---
title: Scalable Ground-State Certification of Quantum Spin Systems via Structured Noncommutative Polynomial Optimization
authors: Jie Wang, David Jansen, Irenee Frerot, Marc-Olivier Renou, Victor Magron, Antonio Acin
year: 2026
link: https://arxiv.org/abs/2604.01555
code: https://github.com/wangjie212/QMBCertify
code_licence: not checked
models: Heisenberg, J1J2
systems: square periodic up to 16x16; J1-J2 10x10 at J2 = 0.2 to 0.6
energy_kind: none
comparable: yes, per site in units of J1
read: part
experiments:
entries:
added: 2026-12-24, Claude
---

**Main result:** Lower bounds on the ground-state energy from large semidefinite programs that use every lattice symmetry. For the square Heisenberg model the bounds for 8x8, 10x10, 12x12 and 16x16 are -0.676370, -0.674768, -0.674200 and -0.674580; the Monte Carlo energies are -0.673487, -0.671549, -0.670685 and -0.669976. For J1-J2 on 10x10 the bounds are -0.599399 (J2 = 0.2), -0.534018 (0.4), -0.521091 (0.45), -0.510813 (0.5), -0.504854 (0.55) and -0.505984 (0.6).

**What we use it for:** The bounds to beat for our certified lower-bound work, and a list of which operators and symmetries make the bound tight.

**Watch out for:** The bounds are numerical output of a solver, not rounded to a rigorous certificate. Ours are certified, so the two kinds should not be ranked as if equal.

**Energies against the listed ones:** these are lower bounds, so they contradict nothing. They limit the room below a listed value.

| Cell | Lower bound | Listed | Most that can be left |
|---|---|---|---|
| J1J2/square_100_P_0.4 | -0.534018 | -0.524361 | 0.0097 |
| J1J2/square_100_P_0.5 | -0.510813 | -0.4976939 | 0.0131 |
| J1J2/square_100_P_0.55 | -0.504854 | -0.48693 | 0.0179 |

Against our own certified bounds for the square Heisenberg model, theirs are tighter: 8x8 -0.676370 against our -0.682447, 10x10 -0.674768 against -0.677895, 12x12 -0.674200 against -0.676603, and 16x16 -0.674580 against -0.675845.

**On our CPUs:** they used 32 cores, 1 TB of memory and the commercial solver MOSEK. We cannot run it whole. The idea to take is their choice of operators, in a smaller program that we then certify.

**Read:** tables, relaxation and cost; version 3.
