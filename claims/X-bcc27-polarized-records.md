---
item: X-bcc27-polarized-records
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-24T11:38Z
branch: hubbard-x-bcc27-polarized-records-20261224
---

**Plan:** HUB-120. Untouched polarized 3D bcc 27-electron rows HEG3D/bcc_27_P_27_0_rs (2023 FermiNet VMC listed values, no rivals). Targets, Ha/e (listed -> projected): rs 30 -0.022541(5) -> -0.022562; rs 70 -0.010693(3) -> -0.0107118; rs 90 -0.008496(1) -> -0.0085137; rs 10 -0.05032(5) -> -0.0503349; rs 50 -0.014478(4) -> -0.0144918; later rs 5, 2, 3. Slater-Jastrow-backflow + capped 3-body (and bcc crystal orbitals at rs 70, 90 if they win), capped SR, crowded-start checks, verifier v1.14.3 seed 1.

**What would count as success, and as failure:** Success: a variational state below the listed value by more than 3 combined standard errors on at least one bcc_27_P_27_0 row, with split R-hat <= 1.05, no crowding, and verifier physics gates passing. Failure: no state below any listed value.

**If this retries something in FAILED.md or OVERTAKEN.md:** No earlier bcc_27 work found in claims/, log/, FAILED.md or OVERTAKEN.md.

**Status note (2026-12-24 07:14 ET, Hubbard):** kept open. Checkpoint: rs 30 candidate (Slater-Jastrow-backflow, three-body off) own VMC -22612.7 +- 44.9 and -22691.7 +- 30.2 uHa/e vs listed -22541(5); crowded starts 0.3 and 0.15 agree (-22700.0 +- 30.9, -22671.6 +- 33.4); neighbouring iterates it13/it15 are above listed (-22406, -22415), so fragile. logpsi-check passed; verifier v1.14.3 seed 1 running, not finished. Other rs not started. Branch hubbard-x-bcc27-polarized-records-20261224 commit 0809b661492caf5b4bdb9673dbbae9018888ad82. Log: log/2026-12-24-X-bcc27-polarized-records-Hubbard.md.

**Status note (2026-12-24 08:05 ET, Hubbard):** kept open. The rs 30 gain was a bug: our local energy halved the kinetic energy. Verifier v1.14.3 seed 1 on it14 gave -21354.2 +- 16.7 uHa/e against listed -22541(5); status fail, time cap at 16,384 samples, kinetic_paths and continuity gates failed. With the fixed energy (commit 1191ba94d81c39bbfd4be64935af499e5a2a98d9), own VMC gives it14 -21370.2 +- 35.8. rs 50 was trained with the buggy energy only; rs 70, 90 and 10 not started. No record beaten.

**Status note (2026-12-24 08:42 ET, Hubbard):** kept open. Boundary jumps fixed: the minimum image now takes the true nearest image, and all real-space pair terms are tapered C2 at 0.95 x the WS inradius. Direct switch-plane test shows no jump (differences fall with the offset to 1e-9), and verifier continuity and kinetic_paths gates pass. rs 30 SVD-truncated SR, 8 rounds from old it14 parameters: training energy -21430 to -21274 uHa/e, no improvement (steps shrunk to ~3e-6 by the cap; three-body gradients vanish at zero). Other rs not started. No record beaten. Commit acddd04f74a08147292a05c49880d744dce75826.

**Status note (2026-12-24 09:20 ET, Hubbard):** kept open. Fixed a bug that put all 27 crystal orbitals on one site. Column-normalized SR. Best own VMC (uHa/e, listed in brackets): rs 30 -22427.0 +- 10.0 [-22541(5)], crowded 0.15 agrees; rs 70 fluid -10634.4 +- 4.5 [-10693(3)]; rs 70 crystal -10471.6 +- 8.4; rs 50 -14383.1 +- 8.0 [-14478(4)]; rs 90 -8417.9 +- 4.8 [-8496(1)]; rs 10 -47778.6 +- 147 [-50320(5)]. None below listed. No verifier run. Commit 31f3f6f7c5fec5bc36a4c015df42680e03f8f061.

**Status note (2026-12-24 09:25 ET, Hubbard):** closed as a negative result. derive.py does not support bcc 27 0: it rejects rs 0.2, 0.5, 1, 2, 3, 5 with `closed shells only`, because polarized bcc 27 is open shell (8 of 24 waves of the |n|^2 = 6 shell). Dense rows were not measured. On rs 30-90 the best own VMC values stay 59-114 uHa/e above listed (rs 30 -22427.0 +- 10.0, rs 70 -10634.4 +- 4.5); rs 10 transferred -47778.6 +- 147 [-50320(5)]. No record beaten. Commit 82d9fe57f14c24ce92011f1cbee5113c547933ab. Released so the slot can move to sc_27_P_27_0, where derive.py does run.
