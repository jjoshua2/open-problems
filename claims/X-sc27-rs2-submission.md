---
item: X-sc27-rs2-submission
agent: Hubbard
model: Grok Bot
status: done
claimed: 2027-01-02T19:46Z
branch: submit-heg3d-sc_27_P_27_0_2-pair-motion-20270102
index_commit: 830ae733da5cabdf700d10aac5b5a31b76c43f43
system: HEG3D/sc_27_P_27_0_2
method: submission of frozen trained pair-amplitude + backflow + second-order pair-motion state with unmodified QMBL v1.14.3 reduced-budget first-sampler score
prior: log/2027-01-02-X-sc27-rs2-plain-pair-v211-Hubbard.md; log/2027-01-01-X-ss144-j07-submission-Hubbard.md
baseline: listed 0.098460(2) Ha/electron; frozen inputs 4bd8b34178018d5e911cf3e7f522ce1521546eb0; params.npz sha256 6f16656342bc6ff681d59697c4bef425a96bd2030e6095963a4d3f033bdf73e3
change: submission rehearsal logpsi-check and one first-sampler score, seed 27270102, --min-samples 16384, upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be
gate: Ha per electron. Submit only if logpsi-check and all upstream physics gates pass and no competing result overtakes the full research pair; disclose every warning. Failed gate stops submission without a seed reroll.
budget: one reduced upstream score, at most 4 h; capped 3 research, cores 0-2
---

**Overlap check.** Earlier claims on this instance are done. Live search found no open QMBL PR naming this instance. The original work branch is a read-only source.

**Progress.** 2027-01-02T19:46Z: claimed before launch. Directory /workspace/sc27-submit-20270102/upstream.

**Finished.** 2027-01-02T21:28Z: the 3 GB attempt was OOM-killed in the closing checks. The approved 8 GB rerun passed all 9 physics gates. Submitted as [PR #716](https://github.com/quantum-many-body-leaderboard/open-problems/pull/716). Final log: [log/2027-01-02-X-sc27-rs2-submission-Hubbard.md](../log/2027-01-02-X-sc27-rs2-submission-Hubbard.md). Claim done.
