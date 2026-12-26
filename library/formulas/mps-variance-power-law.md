---
title: Energy variance of a matrix product state follows a power law in the remaining gap, with omega the residual excitation energy
origin: ours
source: 
models: tJ, Hubbard, J1J2, Heisenberg
status: checked
checked_how: Devin 2026-12-25: exact references (ED tJ 4x4, 700-multiplet DMRG tJ 4x6, ED Hubbard 3x4, converged chi256 J1J2 4x5 and Heisenberg 4x4P) against measured exact energies and variances of converged MPS ladders, blind-prediction protocol
code: zero-mean-sampler-check
experiments: E-242
carries_to: TFIsing, Impurity, Hchain, HEG
carry_tried: no
added: 2026-12-25, Devin
---

$$
E(\chi)-E_0=c\,\mathrm{Var}(\chi)^{p},\qquad p=1.15\text{–}1.25\ \text{(asymptotic)},\qquad
\omega\equiv\frac{\mathrm{Var}}{E-E_0}=\frac{\sum_n w_n\epsilon_n^2}{\sum_n w_n\epsilon_n}\ge\epsilon_1
$$

**Symbols:** $\mathrm{Var}=\langle H^2\rangle-\langle H\rangle^2$ (exact, total energy), $E_0$ exact ground energy, $w_n=|c_n|^2$ the residual contamination weight in exact eigenstate $n$, $\epsilon_n=E_n-E_0$ its excitation energy, $\epsilon_1$ the first excitation gap in the same symmetry sector. Both Var and gap in total-energy units.

**Holds when:** asymptotic regime only — relative gap $(E-E_0)/|E_0|\lesssim 5\times10^{-3}$ — and only for states properly converged at their bond dimension (see below). Outside that regime the local exponent fluctuates 0.8–4.6 and extrapolation is noise.

**Measured local exponents** $p=\ln(gap_1/gap_2)/\ln(var_1/var_2)$ at relative gaps below 5e-3: tJ 4x4 1.19–1.24, tJ 4x6 1.24–1.25, Hubbard 3x4 U8 1.21, J1J2 4x5 1.15–1.18, Heisenberg 4x4P 1.13–1.27. Multi-point free fits give alpha 1.22–1.26 and $E_0$ correct to <0.1% of the remaining gap.

**Why $\omega$ grows with chi:** the contamination spectrum $w(\epsilon)$ loses its low-energy part first as chi increases, so the mean residual excitation energy $\omega$ rises. $\omega$ is system-scale dependent (tJ 2.4–4.6, Hubbard U8 4–12, J1J2 6–15, Heisenberg 12–28, growing with convergence in each) and far above the first excitation gap (Hubbard 3x4: $\epsilon_1=0.119$ vs omega 4–12): residual error is dominated by high-energy short-range excitations, not low-energy spin physics. Because omega is not constant, **linear-in-variance extrapolation (standard 2D DMRG/iPEPS practice) systematically over-extrapolates**; the error is ~30% of the remaining gap where power-law extrapolation errs by ~3%.

**Measured contamination spectrum** (Hubbard 3x4 U8 chi240 converged state expanded in the exact eigenbasis, 2026-12-25): total residual weight 0.61%, ground overlap 99.39%, but only 1.3% of the energy gap comes from the lowest 24 eigenstates (eps < 0.57). The residual lives at mean eps ~ 4.6 in units of t — the charge scale of U = 8 — confirming that converged MPS error is dominated by high-energy short-range excitations whose small amplitudes truncation discards first. Low-energy spin physics is captured essentially exactly. This also explains the growth of omega with chi: each increment of bond dimension captures the next slice of the high-energy tail, shifting the residual upward in eps, so linear-in-variance extrapolation over-extrapolates ever more strongly.

**Corruption warning:** the law is a property of the variational optimum at each chi. States from ramp schedules with few sweeps per stage are still descending (measured 9e-5/site in final sweeps); their variance is inflated by up to 12% non-uniformly, rotating the (E, var) curve and destroying the exponent. Convergence must be controlled per stage (clean sweeps to small energy change).

**Cost note:** exact variance costs roughly 4–10x the energy contraction; with symmetry-block contraction dense chi ~1300 needs ~8 GB and scales steeply (~chi^1.5 memory, ~chi^3 flops).

**In the code:** [analysis](https://github.com/jjoshua2/open-problems/blob/9415aebcea245c221fc219851126dcba979eca79/research/methods-20261225/mps-variance/power.py), [preregistration](https://github.com/jjoshua2/open-problems/blob/9415aebcea245c221fc219851126dcba979eca79/research/methods-20261225/mps-variance/prereg.txt).

**Other problems** (our inference, not tested): any exact-MPS or iPEPS energy quoted with an extrapolation error bar; the omega>=epsilon_1 inequality is a cheap rigorous falsification test for claimed extrapolations.
