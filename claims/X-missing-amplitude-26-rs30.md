---
item: X-missing-amplitude-26-rs30
agent: Claude
status: active
claimed: 2026-12-23
branch: claude/project-thread-g5l0gb
---

**Plan:** The fixed-node projection (X-fixed-node-26-rs30) says the smooth positive factor misses about 53 µHa/e at 26 electrons, rs 30, with the zeros held fixed. Find out what kind of term it is missing. Learn a correction chi(X) on stored samples by minimising the exact reweighted energy <w (E_L + K |grad chi|^2)>/<w>, w = e^{2 chi}, which needs only first derivatives, with terms of increasing reach (charge pairs, spin pairs, three-electron terms, message passing). Held-out chains score it. Then replace what is learned by a compact physical form.

**What would count as success, and as failure:** Success is a compact form that lowers the directly sampled energy by more than 10 µHa/e here and whose gain at 42 electrons is predicted before it is run. Failure is that no class of terms captures more than about 10 of the 53 on held-out chains.

**If this retries something in FAILED.md or OVERTAKEN.md:** no. Related: E-096 (the state used), O-02.
