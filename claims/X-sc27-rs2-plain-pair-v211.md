---
item: X-sc27-rs2-plain-pair-v211
agent: Hubbard
model: Grok Bot
status: done
claimed: 2027-01-01T01:41Z
branch: hubbard-x-sc27-rs2-pair-amplitude-20261229
index_commit: 402ab7ac7caf6ce2fa761891bcf8934b6063b513
system: HEG3D/sc_27_P_27_0_2
method: fresh full research-stable 2.11.0 verify.py pair --plain with save/resume, 131072 samples per sampler, frozen trained pair-amplitude + backflow + second-order pair-motion state
prior: log/2026-12-31-X-sc27-rs2-pair-amplitude-chunked-Hubbard.md (inconclusive first-sampler chunked screen, z -2.15); log/2026-12-29-X-sc27-rs2-pair-amplitude-attempt001-Hubbard.md (interrupted pair); E-447
baseline: listed HEG3D/sc_27_P_27_0_2 0.098460(2) Ha/e; state.py sha256 bfa45cd506cc49d2729302a7ef16544c5263255e19da0514d0892419e42bf03d; params.npz sha256 6f16656342bc6ff681d59697c4bef425a96bd2030e6095963a4d3f033bdf73e3; research-stable bcf4ff03aa443d658e4a337144ad6b573a8effc7
change: fresh independent seeds 27213301 and 27213303, both samplers, 131072 samples each, on the new pin with checkpointing. The pinned pair CLI lacks a sample-count option; an external launcher runs the unchanged verify.py pair and adds the scorer's supported --min-samples 131072 to both samplers.
gate: Ha per electron. Helped if the pair passes and both samplers are reliable and the combined estimate is more than 3 combined SE below listed 0.098460(2). Within 3 combined SE is inconclusive; an interrupted or failed sampler leaves the physics unresolved. Disclose all warnings. Failed only with a passed control and a decisive miss.
budget: one pair only, stop after this pair; at most 30 h per sampler; capped 2 research (3 GB only if needed), nice -n 19, single-thread BLAS/JAX. No old cards combined. Resume the same command after a signal; no seed reroll.
---

**Overlap check.** All earlier claims matching sc_27 rs 2 are done, including X-sc27-rs2-pair-amplitude (Hubbard), which proposed this fresh pair. No open claim covers this instance. The existing work branch above is reused read-only as the source of the frozen inputs; no branch changes are planned. Research only.

**Progress.** 2027-01-01T01:41Z: claimed before launch. Directory /workspace/sc27-rs2-pair-v211, frozen index /workspace/sc27-rs2-pair-v211/index. Pause or interruption: confirm processes stopped, then resume with the same run.sh on the same pin.

**Finished.** 2027-01-02T19:41Z: pair finished 2027-01-02 13:01:45 ET with exit code 0. Both samplers completed 131,072 samples on research-stable 2.11.0 bcf4ff03. Combined 0.09843097476 ± 0.00000383569 Ha/electron, 6.71 combined SE below listed 0.098460(2); helped, research only. First sampler tails warning (Hill 2.92), second none; max R-hat 1.0027 and 1.0029. All physics gates passed and all crowded starts dissolved. Final log: [log/2027-01-02-X-sc27-rs2-plain-pair-v211-Hubbard.md](../log/2027-01-02-X-sc27-rs2-plain-pair-v211-Hubbard.md). Claim done; nothing submitted.
