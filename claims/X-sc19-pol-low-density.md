---
item: X-sc19-pol-low-density
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-24T19:40Z
branch: hubbard-x-sc19-pol-low-density-20261224
---

**Plan:** Target the unclaimed low-density polarized 19-electron simple-cubic cells `HEG3D/sc_19_P_19_0` at `r_s = 20, 50, 100` (listed, Ha/e: -0.03201095(5), -0.014564975(25), -0.007717605(10)). Start from Claude's analytical pair-motion generator (`research/gas-pair-amplitude`, `fork/claude/project-thread-lvyxf2` @ bb432ce7, read-only, engine ranges `47 47 10 10 6 0`), check JAX-vs-engine ln|psi| parity and 0.3/0.15 crowded starts, screen theory energies (20k), then damped training (damp 0.5) where promising, independent 100k-200k evaluations (two seeds if beating listed). At rs 50, 100 record the gap honestly and test a capped 3-body Jastrow if the fluid state sits well above listed. Companion claim X-sc19-polarized-pair-motion covers rs 1, 2, 5, 10 only.

**What would count as success, and as failure:** Success: one or more of rs 20, 50, 100 beat listed by > 3 combined SE with clean 0.3/0.15 crowded starts. Failure: pair-motion states (theory and trained) stay above listed, or fail crowded starts; an honest measured gap at rs 50, 100 is an acceptable outcome.

**If this retries something in FAILED.md or OVERTAKEN.md:** Nothing in FAILED.md or OVERTAKEN.md for sc_19_P_19_0 at rs 20-100.

**Checkpoint 2026-12-24 15:10 EST (work commit fdbd05e4252b6a69d86ec8be5c7bbb3b79d31d21, claim stays open):** derive.py gives NaN at rs >= 22 (three-electron stage, S[0] < 0); pair-only states used at rs 50, 100, and the rs 20 theory state scaled by (rs/20)^0.7 is much better there. Own VMC, Ha/e: rs 20 theory -0.0318420(76), trained (damp 0.5) -0.0319992(10) on 100k, 11.8 uHa/e above listed -0.03201095(5). rs 50 scaled -0.0144892(33) (listed -0.014564975(25), 75.8 above); rs 100 scaled -0.0076662(16) (listed -0.007717605(10), 51.4 above). Crowded starts clean where run. More rs 20 training running. Log: log/2026-12-24-X-sc19-pol-low-density-Hubbard.md.

**Checkpoint 2026-12-24 15:43 EST (work commit baed6486fae198350dcc54b49fb3627548a87494, claim stays open):** own VMC, independent samples, seed 21, Ha/e: rs 20 further-trained (3 more damped steps) -0.0320045(5) on 200k, 6.5 uHa/e above listed -0.03201095(5). rs 50 trained (damp 0.5) from scaled rs 20 theory -0.0145567(4) on 100k, 8.3 above listed -0.014564975(25). rs 100 trained (damp 0.5) from scaled rs 20 theory -0.0077107(2) on 100k, 6.9 above listed -0.007717605(10). rs 20 trained state scaled to rs 50: -0.0145417(13) on 20k, worse. No state below listed; three more damped steps at rs 50 and rs 100 running.

**Final 2026-12-24 15:54 EST (work commit 663e96319bccc37207534c63c5e319efff68aa6c, status done, no beat):** own VMC, Ha/e. rs 20 further-trained -0.0320045(5) on 200k, 6.5 uHa/e above listed -0.03201095(5), crowded starts clean; further training plateaued. rs 50 and rs 100: three more damped steps plateau at training samples about -0.014558 and -0.007711, but every trained state at rs 50 and rs 100 FAILS 0.3/0.15 crowded starts: chains stay clumped at ln psi^2 about 330-725 (rs 50) and 2250-2650 (rs 100) vs ordinary about 93 and 131. Trained rs 50 -0.0145567(4) and rs 100 -0.0077107(2) are therefore not valid bounds. Best clean states at rs 50, 100 are the scaled rs 20 theory states: -0.0144892(33) (75.8 above listed -0.014564975(25)) and -0.0076662(16) (51.4 above listed -0.007717605(10)). Nothing packaged, no verifier run, no PR.
