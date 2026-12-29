# Where the time of a full Hubbard pair goes

`python profile.py VERIFIER FOLDER first second` times one sweep and one local energy of both samplers and splits
each into the state's own code, the wrapper that hands it configurations, and the rest (proposals, connections, JAX).
Add `compact` after `second` for the compacted estimator. FOLDER holds `host_state.py`, `state.npz` and
`instance.json`. `repeats.py` counts repeated rows and times the state with and without them.

Output on 4 CPU cores with nothing else running, 2026-12-29. Entries are milliseconds per sweep or per local energy.

| System and verifier | Step | Total | State | Wrapper | Rest |
|---|---|---:|---:|---:|---:|
| 16x16, 118+118, research 2.9.1 | first sweep | 3190.4 | 2594.5 | 208.7 | 387.2 |
| | first energy | 48.3 | 41.6 | 5.8 | 0.9 |
| | second sweep | 6994.1 | 5284.3 | 419.1 | 1290.6 |
| | second energy | 49.3 | 40.8 | 7.4 | 1.0 |
| the same with pull request 22 | first sweep | 3082.1 | 2629.6 | 19.5 | 433.0 |
| | first energy | 43.1 | 42.0 | 0.2 | 0.9 |
| | second sweep | 6547.4 | 5205.7 | 24.2 | 1317.5 |
| | second energy | 41.7 | 40.6 | 0.3 | 0.8 |
| | second energy, compacted | 124.0 | 122.3 | 0.1 | 1.5 |
| 8x48, 176+176, pull request 22 | first sweep | 6220.3 | 5400.6 | 33.0 | 786.7 |
| | first energy | 84.1 | 81.1 | 0.9 | 2.1 |
| | second sweep | 13876.9 | 11158.2 | 42.8 | 2675.9 |
| | second energy | 95.9 | 91.6 | 1.2 | 3.2 |

One short run each. A pair has 2,304 first sweeps, 1,280 second sweeps and 131,072 energies per sampler.
