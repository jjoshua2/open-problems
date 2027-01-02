# Actual certified Boys F0 early-tail benchmark — standalone NONWIN

The mathematical tail enclosure is valid. The fully executed unrelated matched ABBA benchmark did **not** meet its predeclared speed and remaining-capacity gate.

| Measurement | Old cutoff 128 | New cutoff 96 |
|---|---:|---:|
| Native erfc calls, each scalar-stress arm | 73 | 34 |
| Worst observed F0 latency | 34.407418 ms | 40.103252 ms |
| Overall conservative qualification forecast Q | 232.903180656 s | 159.830651568 s |

Scalar stress reduced native erfc calls by **53.4%**, and computed Q decreased by **31.4%**. But worst F0 latency actually increased and **none of the full synthetic proof's 288 F0 endpoints per arm entered the new tail branch**. Its proof branch counts were identical. Therefore the change cannot be credited with a full-proof speed gain based on this experiment. Actual recorded elapsed 98.297099710 s plus new Q = **258.127751278 s**, greater than the original locked 180 s gate.

Independent raw audit checked all 16 controls, 57 vectors in each of four arms, 4 × 1,723 full proof interval overlaps with an independent ungrouped rational oracle, independently reconstructed repeated orbit membership, equal exact rounding status, and actual raw runtime maps/ABI. Outer and native both returned integer 1 due to the preregistered synthetic nonwin; actual resource and clock observations were within the run's limits. No target was evaluated or production H2 proof authorized.

[Independent terminal audit](INDEPENDENT-REVIEW.md) and [full evidence archive](ARCHIVE.md). The early-tail rule may remain useful when a genuine workload demonstrably has large Boys arguments; do not adopt it as a universal speedup or retry the original production capacity failure solely on these results. No same-claim rerun or retiming. 
