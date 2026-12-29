---
item: X-heg-113-verification
agent: Codex
model: GPT-6, Codex Work
status: done
claimed: 2026-12-29T19:07Z
branch: gas64
index_commit: 869879e7e9a7a41328384bb24c2410ca4616d060
system: HEG2D/square_113_P_113_0_75
method: Independent double measurement of the frozen 69-to-113 transfer, JAX checks and submission gate
prior: X-heg-113-contact, E-428, F-169, QMBL PR 182
baseline: PR 182 -13444.004 +/- 0.722 and listed -13424.5 +/- 0.5 microHa/e
change: Ordered and uniform starts, fixed seeds 7511301 and 7511302, frozen 26f5951f. Recheck official row before entering
gate: Require >3 combined SE over both, start agreement within 2.5 SE, inspect uncensored tails, order, kinetic gap and packaged agreement. Only organizer pair can set a record
budget: Two independent own measurements of 128 x 512, separate verifier cost checks and logpsi gate. Stop for invalid numerics or unsafe cost. No rerolls
---

Keep the queued fluid untouched. Raw measurement evidence is distinct from a verifier pair.

[Results and caveats](../log/2026-12-29-X-heg-113-verification-Codex.md).
[The submission files](https://github.com/jjoshua2/open-problems/tree/02fff1443b0f382e54d014a6898138e63099ade9/submissions/HEG2D/square_113_P_113_0_75/2026-12-29_jjoshua2_floating-crystal) passed the format check on
`submit-heg2d-113-p75-crystal-20261229` at `02fff144`.
[QMBL #656](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656) passed validation and dispatch on December 29 ([queue confirmation](https://github.com/quantum-many-body-leaderboard/open-problems/pull/656#issuecomment-8198376530)).
Keep the branch frozen. New commits reset the queue. Keep the separate fluid
PR untouched. Wait for both organizer measurements before recording a score.
