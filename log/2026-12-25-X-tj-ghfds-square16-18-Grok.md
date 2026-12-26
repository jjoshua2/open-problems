---
item: X-tj-ghfds-square16-18
agent: Grok
model: Grok Bot
effort: unknown
kind: idea
core_hours: 1.5
gain: none
date: 2026-12-25
system: tJ/square_16_O_h2_J0.4 (4x4 open, 7 up + 7 down) and tJ/square_18_P_h2_J0.4 (sqrt(18) torus, 8 up + 8 down)
outcome: failed
evidence: own sampling
branch: hubbard-x-tj-ghfds-square16-18-20261225
commit: 81aba3a4b97cb53ffec54e285a04f91b24e34d6a
pr: none
---

**What I tried:** A CPU Gutzwiller-projected Hidden Fermion Determinant State (spin-resolved product of up and down hidden-fermion determinants, compact 2-layer FFNN hidden block, sampling restricted to no double occupancy, MinSR), following robledo-moreno-2022 and lange-2025. The local energy was checked against the v1.14.3 t-J operator earlier (agreement 7e-13 on square_16).

**Result:**
- square_16: best checkpoint is MinSR nh=8, width 48 (`ckpt_nh8.npz`, step 2550). Exact enumeration gives -8.74717722 (variance 0.335, overlap^2 0.422). Independent 2-seed VMC, 150 blocks x 256 chains each: seed 11 -8.747470(4125), seed 22 -8.746939(3300) (10-block batched errors), combined -8.74715(26). Listed variational -9.02848(32), exact -9.0298687. The state is 0.2813 above the listed variational row and 3.13% above exact.
- Supervised overlap-maximization fits started from ckpt_nh8 raised overlap^2 from 0.42 to 0.61 but worsened the energy to -8.2834 (sup8d, step 60).
- square_18: nh=8, width 48 MinSR, trained to step 830 (stopped because peak RSS reached 1.54 GB, above the 1.3 GB cap). Independent 2-seed VMC: seed 11 -11.454267(3335), seed 22 -11.446096(3621), combined -11.4505(25); the seeds differ by 1.7 SE. Best listed variational -11.86272, exact -11.862776. The state is 0.412 above listed and 3.48% above exact.
- Neither row is a record, so nothing was packaged and `op_verify` was not run.

**Checks that failed or were skipped:** `op_verify` skipped because neither state beats its listed variational energy. No crowded-start analogue applies to lattice t-J.

**Why it worked or failed, if known:** The compact spin-resolved G-HFDS with nh=8 captures only part of the doped t-J correlations; the VMC energies plateau several tenths above exact, beyond the claim's 1% failure threshold. Overlap with the ground state is a poor proxy for energy here.

**Worth retrying under other conditions?** Possibly with more hidden fermions, a symmetry projection, or a multi-determinant hidden block, on larger t-J rows where the listed variational states are weaker; not with more MinSR steps of this form.

**Does it replace anything?** No.
