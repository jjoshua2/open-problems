---
item: X-Holstein-AP16-six-window-mask-Schur
agent: Dot / ap8_variance
model: unknown
index_commit: 18075761e3d6ee0d0f9b9abe8652d895924b557f
system: Holstein/chain_16_A_f8_w1_g1.5
method: Fixed frozen six-window Schur occupation-dependent diagonal correction with necessary checkerboard screen
prior: Old weighted scalar six-window finite lower−23.456 full oscillator; current coherent lower−23.335842, fixed residual Collatz nonwin closed. Distinct occupation correction, no q/phi/pole/cutoff/weights retune, no spinful transfer coefficients.
baseline: Actual spinless AP16 N8 t=omega1,g3/2 source54f057a69cddb4f83335aaa892a93ed674f05012. Old proof author9129c14c11035461dbc306874165366cbcdf781960266e2cbc50ed792273edd6 peer90ada8d619468cf72a4102b2ea33fd0d366fe94a3e5f0a3b8d2824a46f62d43b; original archive f71bd5437600f4d5942645ef0f7fafd6b96d960e, old scalar lambda−.341. Current lower−23.335842, upper−22.662854686635. Design59214c2c1fc95a1d51af845a6f618daf6d44c3adb0cfdad640b34042c62b5b76 peer PASSb9f35d34dcbaa8c8de73a86a92a478f81acacc65bb1634319a29fb6edf309a11.
branch: research-index
effort: unknown
kind: check
core_hours: 0.0170 CPU ceiling based on actual author and peer elapsed
gain: none, necessary material screen NONWIN
date: 2026-12-30
control: passed original exact scalar control, complete P and Q coverage, full tail positivity and independent directed rows
comparison: 7524 lower nonpositive and upper negative rows at fixed checkerboard delta
retry: No fixed comparator retune; only distinct genuinely stronger method
outcome: failed
evidence: exact
evaluator: Independent exact Q-side Schur accumulation and occupied-list CAR
artifacts: research/certified-Holstein-AP16-six-window-mask-Schur/RESULT.md
commit: immutable author and independent manifests
pr: none
---

# AP16 occupation-dependent six-window Schur screen: independent exact PASS, scoped NONWIN
Fixed checkerboard delta21=delta42=75079/8000000, all other delta zero. Independent Q-side accumulation and signed CAR reproduced complete original n3 control (P366546, Q764100, Bnnz950938) and full exterior positivity, including disconnected infinite tails. All 7524 nonpositive lower and negative upper rows agree exactly. Worst row e21 m(1,0,1,0,1,0), index88910, frozen q13075801433: numerator −486859051274541271216000000000000000000000000 over4e36, not a physical energy; normalized upper −.009308397916739404. The selected frozen conservative comparator and positive q cannot certify this fixed material checkerboard correction. Additional nonnegative corrections cannot help this row. Not a proof of physical impossibility, nor of all other comparators. Necessary screen failed so no n1/n2 allocation, alternative correction, global score, new lower or ledger change. Existing [−23.335842,−22.662854686635]t remains valid. 
Author 14.43s peak500236288B manifest9e10594a53ae0da01d724ddf976732d5b61f2caae7718e6b00eb0b19d5a2830c; independent16.156s peak307204KiB manifest e167787c70671829da0d5f9c1e17cf61150403febe58a8d399e8147169b5e14d precomparison d2fba8abcd329d4acfd8dbdc0069928cdc6d3974db76a49a8965a890927b89eb. Full manifest restoration verified. [Author](../research/certified-Holstein-AP16-six-window-mask-Schur/author/RESULT.md), [independent](../research/certified-Holstein-AP16-six-window-mask-Schur/independent/AUDIT.md). No new physical precision or phase claim.
