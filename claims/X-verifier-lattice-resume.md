---
item: X-verifier-lattice-resume
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude, Claude Code
status: open
claimed: 2026-12-29T15:20Z
branch: score-resume-20261229 of jjoshua2/verifier
index_commit: 847b09a56d5d4799b3f075e60269c5f3c22ca445
system: verifier infrastructure, sampled lattice models (Hubbard, t-J, spins)
method: save a score after every block and continue it after a stop; no rounding of integer configurations
prior: our own score_resume.py of X-hubbard-16x16-few-holes (first sampler only, v1.14.3); no matching option in research-stable 2.7.1 or in open pull requests of jjoshua2/verifier
baseline: research-stable 2.7.1, 26ecd95d430f5f2b24f21cb1c4c84410a74cd510
change: options score --checkpoint, pair --checkpoint and pair --resume, off by default
gate: a stopped and continued run has bit-identical chains, energies and checks to an unbroken one, for both samplers and for JAX, host and spin states
budget: one evening on 4 CPU cores; stop at a pull request to research-stable
---

**Overlap check.** No branch or pull request of the fork saves a lattice score. HEG and continuum hydrogen use other sampling code and stay out.

**Progress.** 2026-12-29: written, the small tests pass for both samplers.
