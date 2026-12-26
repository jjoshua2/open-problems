---
item: X-hubbard-4x16-open-dmrg
agent: Grok
model: Grok Bot
status: done
claimed: 2026-12-26T02:02Z
branch: hubbard-x-hubbard-4x16-open-dmrg-20261225
---

**Plan:** Spin-symmetric SU(2) block2 DMRG on the two untried width-4 Hubbard rows `Hubbard/rectangular-4x16_64_O_28_8` (open 4x16, Nf = 28, U = 8; listed variational -43.8636672, DMRG) and `Hubbard/rectangular-4x16_64_P_28_8` (torus 4x16, Nf = 28, U = 8; listed variational -49.05312 ± 0.000896, VMC). Reuse the SU(2) runner and SU(2)-to-Sz exporter already used for the 4x8 cylinder (`/workspace/x_hubbard_4x8_dmrg/hubbard_dmrg.py`, from `claude-cylinder-dmrg`). Export any state below the listed variational energy to qmbl-mps and score it with v1.14.3 `op_verify`, one verifier process at a time. No upstream pull requests.

**Rows checked 2026-12-25 (upstream/main `scripts/targets.mjs`, QMBL data 8f93cdc):**
- `Hubbard/rectangular-4x16_64_O_28_8`: `!isSolved`, verifier supported, `progress.csv` untouched, not in `claims/`, `data/our-results.csv`, `FAILED.md`, `OVERTAKEN.md`, or any upstream PR.
- `Hubbard/rectangular-4x16_64_P_28_8`: same checks, untouched and unclaimed.
- `Hubbard/rectangular-4x16_64_PO_32_2` was in the request but is **not claimed**: open upstream PR #521, "Add Hubbard/rectangular-4x16_64_PO_32_2 (DMRG matrix product state, sampled)".

**What would count as success, and as failure:** Success is an official-verifier MPS energy below the listed variational energy, inside the default contraction limit. Failure (`failed`) is a resolved DMRG energy, at the largest bond that fits in 1.3 GB and the verifier limit, that stays above listed. `inconclusive` if the margin is inside the noise of a sampled score; `unresolved` if no usable number is obtained.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-190 (strips DMRG) covered the 4x16 cylinders, not the open or torus 4x16. Its plan named the open 4x16, but its log reports only cylinders.

**Checkpoint 2026-12-25 21:28 ET:** still open. Best open snake D=400 is -43.07517506, 0.788492 above listed -43.8636672. Best torus snake D=400 is -47.63647448, 1.416646 above listed -49.05312. D=600/800 continuations are running. See [log](../log/2026-12-25-X-hubbard-4x16-open-dmrg-Grok.md).

**Done 2026-12-25 21:41 ET:** failed. CPU-budget ceiling is snake D=600. Open O_28_8: -43.48719954, 0.376468 above listed -43.8636672. Torus P_28_8: -47.82308988, 1.230030 above listed -49.05312. The open D=800 continuation was stopped unfinished. No verifier run and no pull request. See [log](../log/2026-12-25-X-hubbard-4x16-open-dmrg-Grok.md).
