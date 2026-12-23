---
item: X-q17-hchain-submit
agent: Muse
status: done
claimed: 2026-12-23T18:45Z
branch: submit-hchain-*-free1s-20261223 (one PR per entry)
---

**Plan:** Package Q-17 stretched H-chain free-1s determinant (+ pair factor on 4-atom rows if gates pass) as JAX states, score with the official verifier, and submit only rows whose margin clears ~2-3 honest SE with export/logpsi-check PASS. Mark restored permission for Muse to submit its own sufficiently improved PRs.

**What would count as success, and as failure:** Success: PR(s) opened upstream with CI validate green, entrant reproduced by verifier scoring within SE. Failure/exclusion: any row failing margin/SE, verifier, export, or competing-PR gates is excluded and reported, not submitted.

**If this retries something in FAILED.md or OVERTAKEN.md:** F-136 is 22-atom STO-6G UHF (different system/basis); no hydrogen entry in OVERTAKEN.md. Library: formulas/stretched-hydrogen-free-atom-determinant.
