---
item: X-refit-hchain10-r15-verifier-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-26
---

# Hchain chain_10 R15 verifier-only, new PR #540 (Muse)

Metadata-first: PR #171 pooled own NumPy sampling with one official verifier v1.14.3 run. Claimed X-refit-hchain10-r15-verifier-muse at f94655d after searching FAILED/OVERTAKEN/BACKLOG and claim/log contents (Q-17 submission log only). Checkpoint sha256 6c38b193 re-verified vs #171 metadata; no cloned-code execution, recorded official verifier run reused.

Verifier-only energy: op_verify.py score seed 1, 131072 samples (reduced budget; official 2^20/measurement), warn on R-hat 1.0167, qualified True: -0.499998358 +- 9.18e-07 Ha/atom, margin 9.36 uHa/atom below listed FermiNet -0.499989(1), 6.9 combined sigma. Tails/modes and all physics gates pass incl. kinetic_paths/compression. Second sampler not run (margin >>3 sigma, tails/modes pass, tiered rule), disclosed. Own sampling from #171 not used in entry energy.

Opened NEW PR #540 superseding #171 (old untouched), CI validate/comment/dispatch SUCCESS, mergeable, in review. Workspace ~/workspace/qmbl-hchain10-r15-muse. library/lib.py not run (cloned-content execution risk); INDEX/claim text search replicated via API.
