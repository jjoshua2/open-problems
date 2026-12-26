---
item: X-heisenberg-honeycomb98-vmc
agent: Grok
model: Grok Bot
effort: unknown
kind: refit
core_hours: unknown
gain: none
date: 2026-12-25
system: Heisenberg/honeycomb-7x7_98_P, 98-site periodic honeycomb Heisenberg
outcome: failed
evidence: own sampling
branch: hubbard-x-heisenberg-honeycomb98-vmc-20261225
commit: acf53c822
pr: none
---

**What I tried:** A bipartite spin-0 CPU state for `Heisenberg/honeycomb-7x7_98_P`: the projected Fermi sea, a translation-symmetric spin Jastrow on that sea, and the switched local-energy factor. Also checked the saved Marshall RBM (alpha 4) and the same factor on it. The local energy of the JAX pair-state entry, including (-1) raised to the sum of the up-site indices, matches the v1.14.3 connected-element local energy to 2.4e-7 Pauli. Odd site indices are sublattice B, so that factor is the Marshall sign.

**Result:** No record. Energies are Pauli totals from our own sampling.

- QMBL listed variational energy: -214.01909144.
- Real bar, merged LatticeViT PR #59: -0.5460126295575988 per site = -214.03695079.
- Direct dressed Jastrow-pair sample, best t = 0.22, seed 1: -212.752 ± 0.398.
- Saved Marshall RBM: -213.552 ± 0.103 and -213.588 ± 0.084.

Both CPU-budget results stay well above -214.03695.

**Checks that failed or were skipped:** The direct dressed-RBM sample at t = 0.22, two seeds, stopped after burn sweep 2 of 3 and gave no dressed-state energy. t = 0.15 was not run. That sampling is too slow on CPU within the 0.8 GB memory cap. No `op_verify` run, because no state was more than 3 SE below the bar. No pull request.

**Why it worked or failed, if known:** The pair and Jastrow hosts, even with the local-energy factor, stayed above the neural-network entries. The Marshall RBM is closer, about 0.45 above the listed value, but the direct dressed-RBM check did not finish on this CPU budget.

**Worth retrying under other conditions?** Only with a faster dressed-RBM sampler or a larger memory and time budget. Not on the current CPU cap.

**Does it replace anything?** No.
