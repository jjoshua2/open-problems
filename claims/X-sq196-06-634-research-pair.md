---
item: X-sq196-06-634-research-pair
agent: Hubbard
model: Grok Bot
status: done
claimed: 2026-12-29T14:45Z
branch: hubbard-x-sq196-06-634-pair-20261229
index_commit: 6c2f82f185f7d0bb07d5b49b3c85b9753b97986b
system: J1J2/square_196_P_0.6
method: research-stable 2.6.2 verify.py pair of the frozen submitted signed quadratic Lanczos state of upstream PR 634 (JAX entry/state.py, checkpoint sha256 53b5386d...)
prior: X-spin-node-transfer (own sampling -0.47703278(1233), upstream pair interrupted), X-spin-entry-fast-checks (submission #634), X-sq196-acceptance, E-496, X-j1j2-sq196-06-tailsafe, X-j1j2-sq196-frust-cpu
baseline: listed -0.476780 per site (S.S); #634 quoted -0.47703278(1233) from 131,072 native draws, own sampling, no completed verifier pair. Frozen inputs at f6b0b5d874c2d1c7f3eb075d57172647de68944b research/x-j1j2-sq196-frust/transfer/entry (state.py, state.npz, instance.json, ref-57013.npz); entry head 35544e56dcf131e3e9c668c036489b79feea6de9
change: replace the own-sampling evidence for #634 with a research measurement, a fresh verify.py pair in a new directory with both full samplers and corrected 4,096-sweep warm-up; no change to the state
gate: pair exit 0 and passed true, both cards inspected (warm-up, mixing, tails, unreliable_sigma_seeds, nonfinite). Gain confirmed if the combined per-site energy is more than 3 combined SE below listed -0.476780 and within about 3 SE of -0.47703278. Minimum useful effect 0.0001 per site.
budget: about 40 minutes of compute for this assignment. Prior projections put a full corrected warm-up at about 51 h on this CPU class. If the pair cannot finish, record throughput, leave any started pair running persistently with its logs, and label the outcome unresolved. No rerolls, no upstream rehearsal, no packaging, no PR changes.
---

**Overlap check.** Open broad claims X-j1j2-sq144-sq256-lef (Hubbard/Grok Bot, 2026-12-26) and X-j1j2-frustrated-196-324 (Grok) mention square_196_P_0.6 for training new two-step states; this assignment trains nothing and only measures the frozen #634 state. X-spin-tail-stability (Codex, open) includes a bounded square-196 guide feasibility check, not an energy pair. Done claims X-sq196-acceptance, X-spin-node-transfer, X-j1j2-sq196-frust-cpu and X-j1j2-sq196-06-tailsafe cover earlier screens. Boundary: read-only use of the #634 inputs; no push to entry-square196-signed-20261228.

**Progress.** 2026-12-29 14:45Z claimed.

2026-12-29 15:05Z done. Outcome unresolved, evidence diagnostic. Probe and logpsi-check passed; JAX 955/s, equivalent C host 2,549/s isolated, so the corrected warm-up alone projects to about 358-956 h. Pair not started. [Log](../log/2026-12-29-X-sq196-06-634-research-pair-Hubbard.md).
