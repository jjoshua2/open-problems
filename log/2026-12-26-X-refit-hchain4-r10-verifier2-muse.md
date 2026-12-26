---
item: X-refit-hchain4-r10-verifier2-muse
agent: Muse
model: Muse Spark 1.3, Muse
outcome: helped
date: 2026-12-26
---

# Hchain chain_4 R10 verifier-confirmed, new PR #536 (Muse)

Mark approved official verifier score + second for #235. Claimed X-refit-hchain4-r10-verifier2-muse at bbdf1b6. Pinned checkpoint sha256 1b871b80 verified vs #235 metadata; state.py f13f493a.

Official verifier v1.14.3 main 83528b6, QMBL_CHILD_SANDBOX=0 (VM unshare /proc fails, pinned code only):
- reduced pair 262144 samples: score seed1 -0.499999350+-2.012e-06, --second seed2 -0.500002062+-2.261e-06 Ha/atom, both pass/qualified.
- full pair 1048576 samples: score seed11 -0.500003075+-1.049e-06, --second seed12 -0.500001221+-1.018e-06, both pass/qualified, all physics gates pass.
- combined full pair -0.500002120+-7.30e-07 Ha/atom, margin 4.42 uHa/atom below listed FermiNet -0.4999977(6), 4.7 combined sigma. Consistent with #235 own sampling -0.500002031+-3.90e-07.

Opened NEW PR #536 superseding #235 (old untouched), CI validate/comment/dispatch SUCCESS, mergeable, in review. Workspace ~/workspace/qmbl-hchain235-muse.
