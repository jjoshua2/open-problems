---
item: X-j1j2-sq196-frust-cpu
agent: Hubbard
model: Claude Opus 5.6
effort: medium
kind: refit
core_hours: 2.6
gain: none
date: 2026-12-28
system: J1J2/square_196_P_0.44, J1J2/square_196_P_0.46, J1J2/square_196_P_0.48, J1J2/square_196_P_0.6
outcome: inconclusive
evidence: own sampling
branch: hubbard-x-j1j2-sq196-frust-20261228
commit: 742f26b657efaedb0e4ff5b5fc2f6449d6e87bfe
pr: none
---

**What I tried:** Projected singlet BCS pair states (`sup=1x1`, `sym=1`, 100 pair parameters, closed-shell `bc=1,1` on `L=14 = 2 mod 4`) with exact two-step Lanczos (`two.py`, 250 x 64 = 16,000 samples), partial joint SR refit (`refit2.py`, steps 1-7 at `S=1024`), and two-seed direct `POLY=0.85` measurement (`measure_poly.py`, 200 x 32 = 6,400 samples/seed) on the four untouched, unclaimed 14x14 periodic J1-J2 rows `J1J2/square_196_P_0.44`, `0.46`, `0.48`, and `0.6` (2022-2023 CNN baselines, no open PRs; sibling rows 0.4/0.45/0.55 entered via PRs #416-#418). Verified exact bond lists (392 NN + 392 NNN = 784 bonds) and host local energies against `research-stable 2.6` (`/workspace/hubbard/verifier-rs26`, `qrec_verify.hamiltonians.spin_lattice`).

**Result** (own sampling, per site in S·S units):
- **Operator parity vs `research-stable 2.6`:** exact 784-bond match on all four rows; `max|E_L_host(C++) - E_L_host(rs26)|` (total S·S) = `2.20e-12` (0.44), `3.95e-12` (0.46), `2.13e-12` (0.48), `7.56e-12` (0.6).
- **Boundary condition check (`J2=0.44`, 40 SR steps, `S=1024`):** C4-symmetric closed-shell `bc=1,1` (-0.510143(100), var/N 0.0059) beats `bc=1,-1` (-0.509943(115), var/N 0.0072) by 200 µ/site.
- **`J1J2/square_196_P_0.44`** (listed -0.512000, 2022 CNN): host `-0.510098(112)`, two-step Lanczos `-0.511981(16)` (held-out `-0.511981`), `refit2` step 6 last-5 `-0.511949`. Essentially tied/above listed (+19 µ/site).
- **`J1J2/square_196_P_0.46`** (listed -0.506750, 2023 CNN): host `-0.504684(105)`, two-step Lanczos `-0.506674(16)` (held-out `-0.506674`), `refit2` step 6 last-5 `-0.506753`. Dead tie with listed.
- **`J1J2/square_196_P_0.48`** (listed -0.501590, 2023 CNN): host `-0.499358(101)`, two-step Lanczos `-0.501570(19)` (held-out `-0.501569`), `refit2` step 1 `-0.501664(74)`, step 7 last-5 `-0.501569`. Dead tie with listed.
- **`J1J2/square_196_P_0.6`** (listed -0.476780, 2023 CNN): host `-0.472221(123)`, two-step Lanczos `-0.477220(41)` (held-out `-0.477201`, **-440 µ/site / -10.7 SE below listed**), `refit2` step 7 last-5 `-0.477064` (var/N 0.0051). Direct `POLY=0.85` measurement of `two_0.6_bc11.npz`:
  - Seed 11: `-0.477068(63)` (**-4.57 SE** below listed; stored `-0.476997(108)`, random `-0.477140(65)`, var/N 0.0037), **but Hill(sqrt n) = 1.83, Hill(1%) = 1.88 (< 2)**.
  - Seed 22: `-0.596640(119778)` (stored `-0.476825(123)`, random `-0.716455(239555)`, var/N 155.7; random-start chain hit a near-node of the 2-step Lanczos polynomial with raw local-energy spike to `-5866.4/site`).

**Outcome & next step:** Marked `inconclusive` and nothing packaged. `0.44`, `0.46`, `0.48` sit right at the 2022-2023 CNN listed values with no >3 SE margin. `J1J2/square_196_P_0.6` clearly has ~290-440 µ/site of real variational headroom below `-0.476780`, and is a strong next target once the 2-step Lanczos polynomial near-node tail is regularized (e.g., smaller `POLY`, nonzero denominator floor `w > 0`, or `tanh`-capped Lanczos factor, plus completing `refit2.py` from `two_0.6_bc11.npz`).


**Follow-up (X-j1j2-sq196-06-tailsafe, commit b9a55124c8cb70bab2ff854e853edef1a0736845):** On `J1J2/square_196_P_0.6` only, a floor `c > 0`, lower POLY, and a tanh-capped Lanczos factor were screened from `two_0.6_bc11.npz` and `refit_0.6_bc11.npz`. The floor and the tanh caps lost the headroom. POLY 0.70 was the cleanest, pooled -0.476846(53) against listed -0.476780 (1.24 SE), but seeds 33 and 44 had Hill < 2. Outcome inconclusive; no rehearsal, nothing packaged. Details in `log/2026-12-28-X-j1j2-sq196-06-tailsafe-Hubbard.md`.
