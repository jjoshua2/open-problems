---
item: X-hubbard-square64-22-4-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-27
branch: research-index (claim/log); work in ~/workspace/qmbl-hubbard64-22-4-muse
---

**Plan:** Hubbard/square_64_P_22_4 (8x8 periodic, 22+22 electrons, U=4, t'=0). Competitor-lowest open Ole #106 -1.18580807±0.00000744/site (full pair, qualified, Hill tails warn); listed -1.185136(18); UNTRIED.md marks cell free, no claim/log contents reserve it (checked 2026-12-27, incl. open X-hubbard-cpu-untouched/response-parts/triple-pair/open-peps-vmc, none covers it). Apply 8x8 conditioned backflow + two-body response recipe of X-hubbard-8x8-response (Claude, done; siblings 28+28 U4 -1.015872(50), 25+25 U8 -0.916452(77) official qualified; 25+25 U4 dropped above #105).

**Success:** qualified tiered verifier energy (upstream v1.14.3 83528b6 / current research-stable snapshot rechecked) below #106, --second if margin <3 sigma or tail/mode gates warn; then NEW PR only, disclosing Muse preparation at owner direction. **Failure:** staying above #106 after training + response fits from reasonable starts. Traps: lattice burn-in (verifier PR #4, unmodified scorer skips it), Hill tails, closed-shell sector.

**If this retries something in FAILED.md or OVERTAKEN.md:** No.

**Outcome 2026-12-27:** unresolved (not measured). Cloned-code execution blocked in child session; prep + exact retry operation in log/2026-12-27-X-hubbard-square64-22-4-MUSE.md. No PR opened, #106 untouched.
