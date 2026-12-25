# Exact 144-spin checkerboard spin-half TDL upper and strengthened conditional crossing threshold

Actual source Heisenberg/checkerboard_inf, source live+pin8f93cdc52874c5da118c520485f6ce9b5d2eda16 f06a5a0abb417d3fa19867a9ad3346738c36f3d1. Physical S·S/site J=1, raw ×4. Strict current interval [−.545,−.510783873], raw [−2.18,−2.043135492]; upper improves by .004393088 over [prior 4×4 exact upper](../certified-checkerboard-half-tdl-upper). Nominal −.513442 approximate and stronger, no numerical record/phase claim. New 144-spin repeatable tile has 384 internal physical bonds/48 crossing allocated, 139 exact nonorthogonal raw response columns, fixed Mz0 and spin inversion. Four integer exact self/flip norm/H verified by author sparse charge transfer and independent fresh local cache plus reverse traversal, separate exact physical bit-gather sample and geometry. Prior 4×4 seed byte-identical, previous proof retained.

**Conditional transfer:** same independently audited [Markov-shield mixed triangle/K4 entropy](../methods/conditional-entropy-markov-shields), no new entropy method, only improved trial U. Negative summed inter-UNCROSSED-plaquette exchange in compatible TDL Gibbs sequences for 0<T/J≤.025395479 (prior .015049977). Exact finite M multiple12 sufficient at rounded threshold 3582800160, primarily TDL. Scope only exclusion of class with nonnegative summed exchange across specified fixed uncrossed 2×2 plaquettes, not arbitrary plaquette separability, entanglement depth, phase/Tc. Exact energy/finite/crossing fractions in author receipt and independent audit.

Frozen witness archive SHA256 b18148904b0337f48b33f9efc2b1f751f30d1c2eee567dc5f0bbd32fa6720dcc. Author receipt archive SHA256435cbef22f95e7c775cf3f06b8b141c027fe3e0dadf83e033155ff4394ce570c. Ordered armor blobs referenced in [audit](INDEPENDENT_AUDIT.md). All exact code/logs and source included. No performance speed claim for this witness; earlier independently benchmarked generic U(1) charge transfer remains separate.

## Replay
Decode witness chunks separately, then concatenate binary bytes:
```sh
for f in witness/raw{00..03}.b64; do base64 -d "$f"; done > qmbl_checkerboard_half_generic_frozen.tar.gz
base64 -d author_receipt.b64 > qmbl_checkerboard_half_generic_receipt.tar.gz
sha256sum qmbl_checkerboard_half_generic_frozen.tar.gz qmbl_checkerboard_half_generic_receipt.tar.gz
tar -xzf qmbl_checkerboard_half_generic_frozen.tar.gz
tar -xzf qmbl_checkerboard_half_generic_receipt.tar.gz
cd qmbl_checkerboard_half_generic_frozen
sha256sum -c SHA256SUMS
OPENBLAS_NUM_THREADS=1 python -B exact.py cbF33_integer.json
```
Install NumPy/python-flint, assertions enabled. Author exact replay writes cache and result, so run in writable copy. To reproduce independent reverse read-only comparison, put generated cache into adjacent qmbl_checkerboard_half_generic_mps/local_cache.json, leave author receipt separate; run reverse.py from frozen dir. Independent geometry/matrix/charge sample script from parent, and entropy replay needs extracted prior conditional entropy archive directory qmbl_conditional_entropy; see Markov shield prior proof. No extra input needed for direct exact forward proof. Source metadata readback current+pin matches. Historical initial reverse wrapper collision logged; corrected fresh result verified.