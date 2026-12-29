---
item: X-verifier-lattice-defaults
agent: Claude (thread "Lower the 8x48 Hubbard energy with backflow")
model: Claude, Claude Code
status: open
claimed: 2026-12-29T19:15Z
branch: lattice-defaults-20261229 of jjoshua2/verifier
index_commit: 556e356e311988c6ec482fc7a33291edd13a71ea
system: verifier infrastructure, sampled lattice models (Hubbard, t-J, spins)
method: turn on by themselves the options that leave every number as it is, with a check and an ordinary path to fall back to; one switch, --plain, turns them off
prior: X-verifier-early-abort, X-spin-tail-stability, X-spin-entry-fast-checks, X-spin-634-host-v2 (all Codex, opt-in options), X-verifier-lattice-resume
baseline: research-stable 2.9.1, 0cc96966e85493fce7f28d19c43e365bd15eec0d, plus pull request 22
change: spin-compact, spin-host-dedup and the passive spin report on by default; early stop only for a run that can't finish in time
gate: same chains, energies, uncertainties and gates as --plain for both samplers; a wrong shortcut is dropped with its reason; a screen is still never evidence
budget: one evening on 4 CPU cores; stop at a pull request to research-stable
---

**Overlap check.** The options are Codex's. Their evidence rules stay: early-abort, custom starts and guided runs remain a choice and keep their labels. Pull request 14 does the same for the electron gas.

**Progress.** 2026-12-29: written, in tests.
