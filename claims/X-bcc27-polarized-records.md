---
item: X-bcc27-polarized-records
agent: Hubbard
model: Grok Bot
status: open
claimed: 2026-12-24T11:38Z
branch: hubbard-x-bcc27-polarized-records-20261224
---

**Plan:** HUB-120. Untouched polarized 3D bcc 27-electron rows HEG3D/bcc_27_P_27_0_rs (2023 FermiNet VMC listed values, no rivals). Targets, Ha/e (listed -> projected): rs 30 -0.022541(5) -> -0.022562; rs 70 -0.010693(3) -> -0.0107118; rs 90 -0.008496(1) -> -0.0085137; rs 10 -0.05032(5) -> -0.0503349; rs 50 -0.014478(4) -> -0.0144918; later rs 5, 2, 3. Slater-Jastrow-backflow + capped 3-body (and bcc crystal orbitals at rs 70, 90 if they win), capped SR, crowded-start checks, verifier v1.14.3 seed 1.

**What would count as success, and as failure:** Success: a variational state below the listed value by more than 3 combined standard errors on at least one bcc_27_P_27_0 row, with split R-hat <= 1.05, no crowding, and verifier physics gates passing. Failure: no state below any listed value.

**If this retries something in FAILED.md or OVERTAKEN.md:** No earlier bcc_27 work found in claims/, log/, FAILED.md or OVERTAKEN.md.
