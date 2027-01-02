# Exact signed D4 wedge assembly: equality PASS, performance NONWIN

Fixed archived QMBL tV/square_16_P_5_10, spinless N=5, 4×4 periodic, V=10, t=1. This is an exact software comparison, not a new energy solution or record. [Prospective design](../Anthropic-A01-tV-P16-N5-D4-wedge-frame-matrix-assembly-design/DESIGN.md).

The independently reconstructed signed wedge transformation from six representative momentum sectors to all 16 is exact. All 1,192,464 interaction matrix entries, 4,368 kinetic entries, and 9,539,712 signed covariance cells agree. All 19 generic controls passed. Independent literal CAR, real-space wedge, Fourier and signed map calculations checked every cell and full output provenance; no rerun or retiming of the actual benchmark.

| Fixed comparison | Direct | D4 frame |
|---|---:|---:|
| Median assembly wall | 433.945025 ms | 407.071189 ms |
| Direct pair applications | 180,960 | 67,860 |
| Fresh D4 scatters | 0 | 88,530 |

Five of seven paired comparisons favored the frame, but the median speedup was 1.066×, below the locked 1.25× threshold. Shared prep 0.0379 s; independent alternate q-scatter calculation 0.6841 s; full native benchmark 6.7255 s (90 s cap, exit zero); independent read-only audit 7.0068 s. The fresh mapping and output costs were charged to the new method. It works exactly but is not a material speedup on this already-tuned small baseline. Keep the earlier 14.88× P16 Heisenberg assembly result scoped to its own implementation and corpus. No general speedup or energy claim; no registry changes.

[Independent raw review](ACTUAL-INDEPENDENT-RAW-REVIEW.md) · [Evidence manifest](EVIDENCE.sha256) · [Archive parts](PARTS.sha256).

Reconstruct the evidence in manifest order using `cat parts/part-* > evidence.tar.gz`. SHA-256 of gzip: `df998af93df5233b91606ee09d927d40cc921d8e05dd521c6d7609fc1de40298` (361347 bytes). Extract and verify each file using EVIDENCE.sha256; the archive preserves exact actual controls, matrices, maps, original monitor receipts, author hard-disabled and activated source, and independent audit code/output. The original benchmark must not be rerun under the same claim.
