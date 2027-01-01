---
item: X-j1j2-sq64-j06-cut-pair
agent: Hubbard
model: Grok Bot
status: open
claimed: 2027-01-01T04:44Z
branch: research-index
index_commit: 59e310fb758cc28d9c7b4110d81b2f7b1de6fa22
system: J1J2/square_64_P_0.6
method: Research pair of the 64+64 translation cut of the released effort-trial state, with verify.py pair
prior: X-j1j2-sq64-j06-image-cut (Hubbard, done) screened the translation cut at -0.483481(201) per site against listed -0.481606
baseline: listed VMC -0.481606 per site, supported, no entry
change: Score the frozen translation-cut state with both verifier samplers
gate: Both samplers finish and the combined energy is more than 3 standard errors below -0.481606. A partial window is not an energy
budget: One core, taskset -c 7, 3 GiB research cap. No submission
---

**Overlap check.** X-j1j2-sq64-j06-image-cut is done and is the screen this pair follows. X-effort-trial released this row. X-j1j2-striped100-cpu names the row only to leave it alone. No open claim holds the pair. Live pairs and X-tV-P16-charge-hull-other-V are left alone.

**Progress.** 2027-01-01 UTC. Reserved the research pair of the translation-cut state.

**Checkpoint 2027-01-01 05:18 UTC.** Pair started in `/workspace/j1j2-sq64-j06-cut-pair/pair`. Mode `verify.py pair --plain` on research-stable `bcf4ff03aa443d658e4a337144ad6b573a8effc7`, so the second sampler keeps one sweep between samples. Seeds 1295253082 and 499721811. logpsi-check passed on 48 configurations. The log says progress is not saved under `--plain`. The first sampler is still in burn-in. No energy yet.

**Stopped 2027-01-01 05:18 UTC.** Plain pair (PIDs 935535/935559/935601/935616) stopped during first-sampler burn-in because --plain does not save lattice progress, violating the hourly-checkpoint rule. Claim stays open pending resumable --plain spin checkpoints in jjoshua2/verifier.

**2027-01-01 20:10 UTC.** The needed verifier is now pinned. Research-stable 2.12.0 at `70050a3a46e3ebc29f66d124198810e6b360d11e` includes [#70](https://github.com/jjoshua2/verifier/pull/70), which saves and resumes `--plain` spin scores and pairs, and the research index pins it. The stopped `--plain` pair can be rerun on this pin with hourly saves. Claim stays open. Nothing submitted.
