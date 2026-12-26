# Two-position 6×32 verifier evidence

**Partial, research only.** The pinned run is for the unfiltered adjacent sum using the frozen [#287](https://github.com/quantum-many-body-leaderboard/open-problems/pull/287) parameters. It does not test the weighted triple, the bounded steps or any 6×16 state.

* [Initial plan](pair32/plan.json) used seeds 124742862 and 1845592953. Resolving the interpreter symlink bypassed the environment. The first scorer stopped with a missing JAX module before any sampling. No energy. We used a fresh output directory on retry.
* [Corrected plan](full32/plan.json) used Python 3.13.5 in its environment. First and second seeds 61060956 and 3081858552. Budget 131,072 per sampler, four hours each. The plan records the package versions, state and instance hashes. The [generated C++ host](../pack_grouped.py) had SHA-256 16667b67eb40cd67065080d419861b6b0bfe5abc8d4fd82aaaa10dccd6005866.
* The [log snapshot](full32/first.log) shows 59.8 minutes for all 256 burn sweeps on each of 64 chains. The first local-energy check passed with maximum absolute difference 4.21 × 10⁻¹². The [progress snapshot](full32/first.progress) records 8,192 of 131,072 samples after 4669.0 seconds on the first sampler. The second has no score. This is a dated checkpoint, 2026-12-26 at 07:34 UTC. No complete pair, scorecard or new entry energy is established here.
* At 8,192 samples (6.25% of one sampler), the first progress line gave a total energy of −145.687767 with reported sigma .021. Dividing both by 192 yields **−.758790 ± .000109 per site**. Relative to the reported #287 value of −.758635 ± .000020, the apparent gain is .000155 ± .000111 per site under an independence assumption, about 1.4 combined standard errors. The comparison is inconclusive and the interim uncertainty can change. This uses a different estimator from the paired research screens.
* The first block ended at 3,971.3 seconds and the second at 4,212.7 seconds. That second block took 241.4 seconds. At that point the remaining 62 blocks needed to average 164.3 seconds or less to fit the cap. Blocks three and four took 232.8 and 223.5 seconds. At 8,192 draws the remaining 60 blocks would have to average 162.2 seconds or less. Throughput varied on this shared CPU host. [Timing probe](../EDGE_CONTROL.md).

## Reproduction

The run kept the [index at launch](https://github.com/jjoshua2/open-problems/tree/62fe96dd2dd88b82360168025d06f46507833128) fixed. The pins check returned research-stable a634f183511ade81d944d36e5c57b7dbe99a7556 and upstream 83528b6fd8fe40032b6ff8f5d33c30b8a3db42be. The branch's verifier changed subsequently. Keep measurements from different pins separate.

Use the [builder](../GROUPED.md), place the unfiltered grouped-two host and checkpoint in a folder named two, and use the official instance matching the plan hash. INDEX points to the fixed verifier checkout. PY is the environment's Python executable, without dereferencing its symlink. OUT is a fresh run directory. No diagnostic kernel was passed. The wrapper chooses new seeds for a new pair.

~~~sh
export OMP_NUM_THREADS=5 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export OMP_WAIT_POLICY=PASSIVE JAX_PLATFORMS=cpu
"$PY" "$INDEX/verify.py" --pins
"$PY" "$INDEX/verify.py" pair --instance-file instance32.json \
  --state python:two/host_state.py:build --params two/state.npz --dir "$OUT"
~~~
