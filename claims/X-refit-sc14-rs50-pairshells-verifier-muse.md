---
item: X-refit-sc14-rs50-pairshells-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
status: done
claimed: 2026-12-25
branch: muse-heg3d-sc14-rs50-pairshells-verifier-20261225
---

**Plan:** Pair-shell extension refit of HEG3D/sc_14_P_7_7_50 (listed
variational -14626.31 uHa/e, no open PR; #223 withdrawn). Prior Muse
joint SR of beyond-modes base + smooth crowding/pair extras saturated at
official verifier reduced -14617.69+-3.04, 8.6 above listed, log retry:
pair-amplitude/pair-motion or crystal-orbital form. This lane extends
the pairing-matrix pair modes from shells m<=4 to m<=13 with new
zero-init shell weights (exact superset at zero, smooth periodic plane
waves, no MIC kink), seeded from the joint-lane params as data, SR
training own sampler only, then cheap pre-screen
(kinetic_paths+compression+smoothness) and official verifier energy
only under the tiered rule (Mark 2026-12-25): 8k-16k reduced qualified
+ disclosed counts, warn OK, --second only if margin within ~3 sigma
or tails/modes warn. Never own-sampler submission energy.
Grepped all 437 claim contents: prior sc14 rs50 claims done, no open
overlap; BACKLOG/FAILED/OVERTAKEN/library INDEX text-searched;
library/lib.py not run (cloned-content execution-risk), INDEX search
replicated.

**Success:** verifier energy qualified, below listed, submit own PR
CI pass quoting verifier energy + reduced budget.
**Inconclusive:** measured inside bars/below gate/unqualified.
**Failed:** resolved above listed. **Unresolved:** blocked/no number.

**Amendment 2026-12-25:** pair-shell extension screened first:
zero-init parity exact, SR gradient predicted gain only 0.014 uHa/e
(saturated, Newton step ~1e-4). Continuing instead with further
joint SR rounds of base+extra+pairshell on fresh banks (prior joint
round gained 2.7 screen / 2.9 verifier), same tiered verifier rule.
