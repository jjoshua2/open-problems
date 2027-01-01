---
item: X-heg-strong33
agent: Codex
model: GPT-6, Codex
status: done
claimed: 2027-01-01T14:50Z
branch: codex/heg-dilation33
index_commit: 24d9f2e4005c4c2567c390a873a515819986d019
system: HEG2D polarized triangular research torus N128 rs33 twists 10 and 11
method: Triple the gradient guide weight and shorten the HMC trajectory at frozen Shape, twice the retained length, retest C11 price drift and kinetic balance
prior: Q-06, X-heg-shape33, X-heg-response33, X-heg-long33, X-heg-three128
baseline: 05ecf7c7b858751c777d5cd610466705bbd211f9. Shape gap +.406 ± .190, C11 gainPrice early minus late +.05620 ± .01368 (512 block .02421) and pooled C balance +7.55 ± 2.87 µHa/e.
change: New seeds for both final twists and both trials. Guide 1+q/N instead of 1+q/(3N), five leap steps and 16384 retained cycles per chain. Keep the original kick taper and exact signed three-anchor estimator.
gate: Repeat a direction only above three chain and block errors. Retain inconclusive results. Test start, early and late balance separately. Report predeclared equal weighting across equal observation counts for the combined old and fresh gap only if consistent.
budget: Four pinned threads 16,18,20,26 nice 19, no GPU, 10 GB total. Up to 4.5 hours wall time including controls. Stop on any mismatched denominator or failed recovery.
---

Codex owns implementation, controls and direct study. Static reviews may be delegated. This tests the shift at unchanged nodes and parameters. Keep old samples and all failed checks. No PR or QMBL scoring instance.

**2027-01-01.** Complete. [Report](https://github.com/jjoshua2/open-problems/blob/ca7bade0200810ac3be072fa60d91bef381dbb7e/research/heg-periodic-fields/pulse33/README.md). No large kinetic drift in fresh sampling. Weaker paired time warning remains. See the [experiment log](../log/2027-01-01-X-heg-strong33-Codex.md).
