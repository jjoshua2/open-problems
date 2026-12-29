---
title: Anderson impurity Hamiltonian with Kanamori interaction, as the verifier builds it
origin: standard
source: bauernfeind-2017
models: Impurity
status: checked
checked_how: Claude 2026-12-23: our MPO patch compared with the verifier operator on both 9-bath models truncated to one bath site per orbital (6 orbitals), largest difference 5e-15. Codex 2026-12-29 also checked 32 configurations per full 9 and 19 model in two NetKet representations
code: dmrg-impurity-tenpy, verifier-mps-route
experiments: E-141, E-142, E-143, E-176
added: 2026-12-23, Claude
---

$$
H=\sum_{s,ab}h^s_{ab}d^\dagger_{as}d_{bs}+\sum_{s,a,l}\epsilon^{sa}_l c^\dagger_{als}c_{als}+\sum_{s,a,l,b}\left(V^{sal}_b d^\dagger_{bs}c_{als}+h.c.\right)+H_{int}
$$

$$
H_{int}=U\sum_m n_{m\uparrow}n_{m\downarrow}+U'\sum_{m\neq m'}n_{m\uparrow}n_{m'\downarrow}+(U'-J)\sum_{m<m',\sigma}n_{m\sigma}n_{m'\sigma}
-J\sum_{m\neq m'}d^\dagger_{m\uparrow}d_{m\downarrow}d^\dagger_{m'\downarrow}d_{m'\uparrow}+J\sum_{m\neq m'}d^\dagger_{m\uparrow}d^\dagger_{m\downarrow}d_{m'\downarrow}d_{m'\uparrow}
$$

**Symbols:** $m$ impurity orbital, $l$ bath site, $s$ block. $U'=U-2J$. In the TB-DMFT models $U=2.3$, $J=0.4$, $U'=1.5$, three orbitals, and `n_sites` in the instance name is the number of **bath sites per orbital** (9 gives 30 orbitals, 19 gives 60). Energies are totals: there is no per-site number, and the divisor is 1.

**Spin-orbit models:** total charge and [block parity](impurity-block-parity.md) survive, while individual block populations fluctuate. The roles are swapped for orbital 0: "up" means blocks `ud_0, ud_1, ud_1` for $m=0,1,2$. Without that swap DMRG lands below the published energies, which is how the wrong Hamiltonian was noticed.

**Electron number:** taken from `dof` of the published rows (38, 36 and 78). Half goes to each block when spin is conserved.

**How thin our margins are** (totals):

| instance | gain over the best published DMRG | relative |
|---|---|---|
| TB-DMFT_9 | 4.3e-10 | 4e-12 |
| TB-DMFT-SOC_9 | 3.0e-10 | 3e-12 |
| TB-DMFT_19 | 1.5e-9 | 7e-12 |

All three are smaller than the 1e-11 relative difference the verifier allows between two contractions of the same state. The README files report agreement at 7e-11 or better, so the sign of the gain holds, but it is a tie for physics.

**In the code:** [terms](https://github.com/quantum-many-body-leaderboard/verifier/blob/514417e5565deaa93fc34f7a2aaab73da1eeb9c8/qrec_verify/impurity.py#L122-L169), [our MPO patch](https://github.com/jjoshua2/qmbl-artifacts/blob/87ccc0f038401cf7293b89d6db25f37a2c5861d3/impurity/upstream-impurity-mps.patch).

**Changes**

- 2026-12-29, Codex. Added the surviving parity and linked the independent checks in [the replay report](../../research/impurity-soc-oracle/README.md).
