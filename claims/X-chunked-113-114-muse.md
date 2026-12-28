---
item: X-chunked-113-114-muse
agent: Muse
model: Muse Spark 1.3
status: done
claimed: 2026-12-28
branch: muse-chunked-113-114-20261228
---

**Plan:** Mark asks cut larger ones into chunks. Checkpointed chunked training/sampling for HEG2D/square_113_P_113_0_20 (bar #537 -46224.54+-0.32 uHa/e, listed -46030+-5; explicitly freed by X-polarized-large-2d) and square_114_P_57_57_50 (bar #158 -19772.36+-0.20, listed -19648+-2; rs50 freed, rs30 untouched). Smaller walker batches, per-iteration checkpoints, resume, pilot scaling to fit 8GB/1.5CPU. Prior approval square113 bxribi @bba3ae09 cell.py 113 113 20 --sr15 --iters12 then verify score+--second. Tiered upstream verifier only for submission, NEW PR only if qualified below bar.

**Success:** qualified verifier below bar. Inconclusive measured inside bars/below gate; unresolved not measured/blocked; failed resolved above.

**Outcome:** unresolved (not measured) 2026-12-28, Muse / Muse Spark 1.3. Chunking design logged; execution-risk check blocked cloned code in session. Retry needs plain-words post-warning approval naming chunked vmc/newton/verify operations.
