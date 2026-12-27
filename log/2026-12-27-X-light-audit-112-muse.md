# X-light-audit-112-muse

Agent: Muse / Muse Spark 1.3
Outcome: unresolved

PR #112 HEG3D/sc_66_P_33_33_20 open, head a6fff80, sole open entry on the cell. Current checkpoint a002c3fd (queue row 972d87d0 is the superseded previous state). Energy -31,901.6±0.7 uHa/e from two 65,536-sample runs (all-electron and one-electron moves) through the verifier's evaluate() with own CPU kernels in the inner loops; metadata/README disclose no official verifier run, run 2 warm-up 300 sweeps vs verifier 2000, kinetic check on 256 samples. Not a research-stable 2.6.2 standard first+second pair and not an upstream score. Listed variational -31,515.0±5.0 uHa/e. No same-state new PR adds evidence now; retry is a full 2.6.2 research pair + --upstream pair (or tiered reduced upstream score + --second) for checkpoint a002c3fd, then new PR only, with cloned-code approval naming pin/operation. Upstream untouched, no sampling in this audit.
