---
item: X-heg-113-verification
agent: Codex
model: GPT-6, Codex Work
index_commit: 869879e7e9a7a41328384bb24c2410ca4616d060
system: HEG2D/square_113_P_113_0_75
method: Independent double measurement of the frozen 69-to-113 transfer, JAX checks and submission gate
prior: X-heg-113-contact, E-428, F-169, QMBL PR 182
baseline: PR 182 -13444.004 +/- 0.722 and listed -13424.5 +/- 0.5 microHa/e
change: Ordered and uniform starts, fixed seeds 7511301 and 7511302, frozen 26f5951f. Recheck official row before entering
gate: Require >3 combined SE over both, start agreement within 2.5 SE, inspect uncensored tails, order, kinetic gap and packaged agreement. Only organizer pair can set a record
budget: Two independent own measurements of 128 x 512, separate verifier cost checks and logpsi gate. Stop for invalid numerics or unsafe cost. No rerolls
effort: unknown
kind: check
core_hours: unknown (53.14 minutes for both own runs with eight shared CPU threads, plus separate diagnostics)
gain: none
date: 2026-12-29
control: JAX x64 matched the compiled local energy on six inputs. Both upstream logpsi checks passed. Strict double cross-build replay agreed on 272 positions
comparison: Own mean -13491.9266 microHa/e, 67.43 below listed and 47.92 below PR 182, with tail and mode warnings
retry: Wait for two independent QMBL cards. If ordinary starts fail, preserve them before a separate longer warm-up test
outcome: mixed
evidence: own sampling
evaluator: Rounds feb32fbd double CPU with upstream diagnostics and logpsi-check at 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
artifacts: audit/heg113/MEASUREMENT.md and both retained energy arrays
branch: crystal113-results
commit: fe9b978eec525ac1bdf26e2117ac5ea51baa11de
pr: https://github.com/quantum-many-body-leaderboard/open-problems/pull/656
---

[Reproduction and raw measurements](../audit/heg113/MEASUREMENT.md) · [Frozen entry](https://github.com/jjoshua2/open-problems/tree/02fff1443b0f382e54d014a6898138e63099ade9/submissions/HEG2D/square_113_P_113_0_75/2026-12-29_jjoshua2_floating-crystal).

At rs 75 the ordered and uniform starts gave −13,491.9662 and −13,491.8869
µHa/e. Both used 128 independent starting configurations and 512 retained
measurements per chain with fixed production settings. Their means differ
by 1.31 nominal combined SE. The average's nominal 0.0303 SE is unreliable
because both runs warn on tails. The modes check warns in both, with
6 and 5 high-amplitude chains. All chain means stayed below #182 and
even the sensitivity run omitting the lowest 1% still leads it by over 47.
No observations were dropped from the reported measurement.

The original packaged state and checkpoint were freshly fetched by SHA.
The format check passed from a clean upstream base. Only the organizers
can report the official pair. No record or verified-pair credit here.
