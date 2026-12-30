---
item: X-spin-634-vector-width
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2026-12-30T19:18Z
branch: research-spin-vector-width-20261230
index_commit: f7773dd767286ad20a3f8fc023068f81ec3ca43b
system: J1J2/square_196_P_0.6 (QMBL #634)
method: Test a CPU vector width matching the compiled target for the square 196 inverse and panel products
prior: X-spin-634-pivot-scan, X-spin-634-lazy-guide, X-spin-634-burn-kernel
baseline: Verifier #34 1269ce378b34cf7d86f2079988247e9066d0df5d, signed state f6b0b5d874c2d1c7f3eb075d57172647de68944b. GCC 14.2 x86-64-v3 target on an AVX512 host
change: The secondary portability check of the pivot experiment showed an AVX512 ABI warning and slow paths with the older instruction set. Test native-sized vectors in place of emulated 64-byte vectors. No change to proposals or score.
gate: Development seed 3031196. Hold out seed 3037196 for 2048 mixed paths in 16 alternating batches with all decision bits, endpoints and metadata matching, lower median CPU by at least 10 percent and paired 95 percent interval favoring the change. Keep the AVX512 arithmetic and compare its generated code. Stop on held-out mismatch.
budget: Offline, one CPU for probes up to one CPU hour. Reuse the signed files, no new sampling or changes to the active job or index pin.
---

The other open claims on #634 cover the active full pair and the original 512-bit panel optimization. No Ryzen hardware timing claim.

**Closed December 30.** [Report and caveats](../log/2026-12-30-X-spin-634-vector-width-Codex.md). Folded into [#34](https://github.com/jjoshua2/verifier/pull/34) as a separate commit so the initial AVX2 slowdown and its correction can be reviewed together. No change to the live job or released verifier.
