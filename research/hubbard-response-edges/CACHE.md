# Research energy cache audit, 26 December 2026

**Rebuild the study library with `bash build.sh` before more measurements.** Repeated one-row calls in the old [research wrapper](https://github.com/jjoshua2/open-problems/blob/db29b8ef51647a2085a7b464836a36ae437e75cc/research/hubbard-response-edges/orbit.cpp) can return wrong energies while log amplitudes still agree. In the reproduced sequence, 10 of 12 singletons disagreed with the corresponding six-row batch. Maximum discrepancies were .132203 and .146214 per site. [Before](cache-before.log) · [after](cache-after.log) · [patch](https://github.com/jjoshua2/open-problems/commit/a1d792ee9380b325fd9619837491584901057ea6) · [regression](probe_cache.py).

The wrapper constructed a new Fast on the stack for each worker invocation. The thread-local site cache was keyed on its address and change counter. The same address, first counter value and system size could recur across object lifetimes. Clear the worker's owner pointer at both ends of the parallel region. The original submitted hosts keep objects between calls. No submission was patched.

## Scope

[Replay](cache_audit.py) reconstructed every archived parent and sampled neighbor for the baseline, translated-window and edge tests on seeds 701, 735, 791, 933 and the long repeats 1619 or 1613. This includes all eight 6×32 parent terms on 701 and the one available edge term there. It rebuilt their energies, logs and signs after the fix. [All 153 groups](cache-audit.csv) matched bit for bit.

| Cell | Component evaluations | Different |
|---|---:|---:|
| 6×16 | 43,008 | 0 |
| 6×32 | 40,320 | 0 |

These large batches do not recreate the problematic call pattern. This audit covers the specified archives. It does not clear every other downstream script, derivative pilot or unarchived call. Recheck standalone or tiny batches made with the old shared object. The new [direct](DIRECT.md) energies ran in fresh processes after the patch. The draws had already started using the previous binary. They used the persistent thread-local sampler and the stateless amplitude path, neither of which calls the affected stack wrapper. All retained amplitudes were rebuilt during measurement.

The [original #225 and #287 hosts and the triple](direct_hosts.log) were tested separately by singleton, batch and connected-list evaluation. No stale-row error appeared there. This is distinct from the verifier's historical warm-up audit. No pair data, submission or leaderboard entry changed.

From this directory after fetching inputs and building the patched library:

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
OMP_NUM_THREADS=1 python3 probe_cache.py
OMP_NUM_THREADS=3 python3 cache_audit.py
~~~
