---
item: X-mps-d1100-chunk-muse
agent: Muse
model: Muse Spark 1.3
date: 2026-12-28
outcome: unresolved
evidence: verifier v1.14.3 code inspection (83528b6), issue #18, PR #14, checkpoint metadata; no mps-score run, no PR
---

# MPS D1100 chunking — unresolved, no official route fits 8 GB

Mark: "Can't you cut up larger ones into chunks?" State: J1J2/square_64_O_0.8
D1100, sha256 912d8e87…, chi_max 4804, MPO max D 29, block2 exact
-0.5054886596/site (27.2 µ/site below #228 -0.5054614099; NOT verifier energy).

## What chunking already exists in official verifier v1.14.3
- `qrec_verify/mps.py:contract(chunk_bytes=2e9)` chunks `_env_step` over the
  right bond index b'. Intermediates T1/T2/T3 are chunk-bounded.
- But `chunk_bytes` is hardcoded: no CLI flag, no env var in op_verify.py
  mps-score. `--host-chunk`/`--chunk-size` belong to sampled `score`, not
  mps-score. `--max-gb`/`--max-tflop` only move the size gate, not memory.
  `--variance no` / `--n-samples 0` already assumed.
- The unchunked part is the environment pair: L and out are each
  chi^2*D float64 = 4804^2*29*8 = 5.35 GB, pair 10.71 GB. Site tensor +
  conjugate 0.74 GB. Chunk intermediates at default budget ~0.50 GB each.
  Peak ~12.4 GB (gate estimate 14.5 GB incl. 2*chunk_bytes allowance).
- Reducing chunk_bytes 2e9 -> 1e7 (if it were exposed) only cuts peak
  12.45 -> 11.45 GB. Environment pair alone exceeds the 7.8 GiB VM.
  Chunking the contraction columns cannot fix a dense environment that
  does not fit. Float32 storage does not help: `_as_working` upcasts to
  float64 and cost itemsize is fixed by the float64 dtype label.
- Swapfile: swapon Operation not permitted (tested 2026-12-28). Even with
  swap, L is re-read for every b' chunk (22 chunks/site x 64 sites), so
  paging would thrash.

## Truncation to fit loses the record
- Env pair fits ~5.7 GB at chi 3500 (peak ~7.1 GB borderline uncontended),
  chi 3300 pair 5.05 GB. chi/multiplet ~4.37, so chi 3500 ~ 800 multiplets,
  chi 3300 ~ 755.
- Grow curve: 700 mult -0.504948193, 1000 -0.505363367, 1100 -0.505473757.
  Interpolated 800 mult ~-0.50515, ~300 µ/site above #228. #228 itself
  (1000 mult, chi 4324) has env pair 8.68 GB — already over this VM.
  Per-bond allocation cannot help peak: every interior site needs both
  adjacent bonds small, so all bonds must cut to ~3500.
- Conclusion: no truncated descendant is expected to stay below #228.
  Not measured; interpolation only, no energy claimed.

## Routes that would work, none official today
1. >=16 GB host, unmodified v1.14.3 mps-score --variance no. Maintainer
   measurement route; checkpoint preserved in qmbl-artifacts release.
2. Verifier PR #14 (open, mergeable, unmerged since 2026-12-25):
   symmetry-block contraction. Tensors here are ~10% nonzero (Sz blocks);
   PR #14 table: J1J2 8x8 J2=0.8 chi4324 dense 1415 Tflop/12.9 GB ->
   blocks 22.3 Tflop/4.3 GB. D1100 would be ~5 GB, fits. Issue #18
   (2026-12-27) asks maintainer to merge it. Until merged, PR #14 energy
   is patched-verifier evidence, not submission evidence under Mark's
   official-verifier rule.
3. New verifier PR: expose --chunk-bytes plus environment row-block
   streaming (out/L as memmap, _env_step in a'-blocks). Mathematically
   identical, RAM peak ~1-2 GB. Still needs maintainer merge to count.
4. Hamiltonian-term chunking (210 pair terms, small-D MPOs, sum exact)
   using official contract() per term: own contraction, no scorecard/
   gates — research check only, not a submission energy.

No mps-score run attempted (same size/settings as Dec 27 OOM; skill rule
against repeating). No PR. #228 untouched.
