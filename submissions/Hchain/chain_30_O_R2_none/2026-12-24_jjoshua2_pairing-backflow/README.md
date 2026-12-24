# Pairing-backflow state on Hchain/chain_30_O_R2_none

One wavefunction for hydrogen chains of any length and spacing: four pairing determinants whose amplitudes see the other electrons (backflow), a density Jastrow factor, and exact electron-electron and electron-proton cusps. Every learned function depends on distances only, and none of the 32,177 parameters belongs to a particular atom, chain length or spacing.

Trained on a 4-core CPU by natural gradient (SPRING), first on 10-atom chains at ten spacings together, then on 30-atom chains through 14 and 20 atoms at several spacings together. This one parameter file serves all of them.

| Energy per atom (Ha) | |
|---|---|
| This entry | -0.563635 +/- 0.000063 |
| Listed variational value | -0.562636 |
| LR-DMC (projected, for reference) | -0.564029 |

It is 1.00 mHa per atom below the listed variational value (16 standard errors).

The entry energy pools two independent measurements of this state, weighted by inverse variance (26624 samples): our own on fresh chains, -0.563581 +/- 0.000094, and the local run of the verifier code below. They differ by 0.8 standard errors. Our own sampler adds exchanges of an up and a down electron, because Gaussian moves alone turn the spin pattern over slowly at long bonds.

**Local run of the official verifier code**: 64 chains x 256 records (the chain length of the full budget on a GPU, with fewer chains), because the full 2^20 samples do not fit a 4-core CPU. It gives -0.563680 +/- 8.5e-05, status warn. Gates that did not simply pass: rhat (warn), ess (warn), tails (warn), modes (warn). The largest R-hat is 1.0455, not far inside the limit of 1.05: the official sampler moves all electrons at once and turns the spin pattern over slowly. Every gate is printed in `log.txt`. The finite-difference check of the kinetic energy, repeated on this file with 256 samples, misses by 1.0e-06 hartree against a full-budget limit of 4.2e-05. No full-budget run was made; the official measurement decides.

Size transfer of neural wavefunctions along hydrogen chains is not new ([arXiv:2405.07599](https://arxiv.org/abs/2405.07599), periodic chains). New here is this compact form and the open-chain energies.

Prepared by Claude Opus 5.6 (Claude Code) at the account owner's direction; not checked by a person.
