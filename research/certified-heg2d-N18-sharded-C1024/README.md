# Fast spectator-key 2D transfer: N18 9+9 square periodic Gamma, rs=.1

Actual official QMBL HEG2D/square_18_P_9_9_0.1 metadata blob 60f8b8d9eff649c826490a4e141d0aed9723ab55 checked live Dec24 2026, no accepted variational bar (projected FN-DMC 40.130000±.010000 Ha/e and ph-AFQMC 40.140±.020). Pending #86 HF 40.2691103±.012433, #211 Ole independently combined verifier 40.13109849±.000678, #296 Mark pair-motion/backflow 40.13027±.00035 (two compiled-scorer runs, tails warnings, not unmodified verifier). Our new exact upper **40.1315880053 Ha/e** remains 1.3180053 mHa/e above strongest pending #296 and 0.4895153 mHa/e above #211's center. Do not submit as stronger than pending. This is a rigorous deterministic finite state and algorithm transfer proof, not exact ground state or extrapolation. Existing C12 independent certificate 40.1747994861; metadata file includes checked neighboring densities but not tested here.

## Hamiltonian
Actual 2D square side L=sqrt(pi*N)*rs, N=18, 9+9 spin. Orbitals integer 2-vectors |m|²≤C sorted by (norm²,mx,my), up first then down. Physical 3D 1/r interaction on plane, not logarithmic 2D electrostatics. H=(2*pi²/L²)T+(1/L)V+N*xi/(2L), T=sum occupied squared integer momentum, V diagonal exchange minus 1/sqrt(s), antisymmetrized offdiag direct minus exchange 1/sqrt(s), q=0 omitted for neutral background. xi_square=-4+2 sum_{m∈Z²\{0}} erfc(sqrt(pi)|m|)/|m|. Independently validated official verifier conventions in prior qmbl_deterministic_heg2d/frozen_2d, same rational Ewald interval [-3.9002649200021136,-3.9002649200006596]. cert_math2d.py retains exact rational Machin pi, integer sqrt, alternating erf/Taylor exponential interval with bounded omitted lattice tail, encloses signed integer Coulomb groups /sqrt(s), computes trial energy rounded outward to multiples 1e-10.

## Spectator key dimension transfer and memory improvement
Each valid state has 18 distinct occupied indices, separately 9 up and 9 down, total momentum zero. Distinct determinants linked by a two-body Hamiltonian must differ by exactly two orbitals; one substitution cannot conserve both spin and momentum except identity. For each state, remove all 153 choices of orbital pair, key by 16 sorted common spectator indices. Two distinct states sharing key differ by those unique orbital pairs. No missing or double-counted unordered offdiag pair, exact fermion removal parity (-1)^(i+j-1) in zero-based positions, product of removal parity signs gives Slater-Condon sign. Hermitian pair contributes factor 2. Integer trial amplitudes ≤1e12; all signed 128-bit accumulators checked, integer group sums. No floating-point energy enters final certificate. The numerical matrix-free optimizer uses physical finite Hermitian H, diagonal-preconditioned two-vector Rayleigh steps, not nonvariational transformed energy.

The original 3D spectator-key implementation ported to 2D exactly reproduces previous C12 upper [40.1747994860,40.1747994861]. A second sharded implementation handles high-cutoff memory: compute xor of deterministic mixed hashes of each spectator's orbital index, equivalent to xor of all 18 minus the two removed keys. Eight shards by low three bits; hash only assigns the shard, full 16-integer key sorting/equality still governs contractions. Equal keys necessarily in same shard; hash collisions across different keys harmless. Every nonzero state contributes exactly 153 keys, checked global count. Exact certificate processes one shard at a time. Matrix-free optimizer retains compact records only from non-singleton groups, discarding full spectator keys; singleton groups cannot contribute offdiag. Exact sharded and original unsharded contraction match C12 every integer term, and independently match selected C576 260,193-state norm/T/all Coulomb numerators bit-for-bit. Independent direct pairwise Python audit on 421 mixed rank0/2/3/4 states matched all integer components and 2,658 nonzero unordered edges, including 592 doubles/triples and 538 doubles/quads. No direct brute-force approximation.

## Results
| state | dim | exact upper Ha/e | improvement from prior stage mHa/e |
|---|---:|---:|---:|
| C12 original | 1701 | 40.1747994861 | — |
| C256 CID | 86317 | 40.1329393036 | 41.8601825 |
| C576 CID | 200193 | 40.1321875830 | .7517206 |
| C576 + 60k selected | 260193 | 40.1318450386 | .3425444 |
| C1024 + retained selected | 423145 | **40.1315880053** | .2570333 |

Final interval [40.1315880051,40.1315880053] Ha/e. Previous C12→C1024 total gain 43.2114808 mHa/e; significant high-q truncation effect in 2D, consistent with Coulomb 1/|q| rather than 3D 1/q² and high-q second-order tail ∝1/C (qualitative, not energy extrapolation). Same low-q coherent T2² product + residual selection from 3D transferred: 40k disconnected plus 20k connected residual from 1000 top parent, creation cutoff50, total kinetic ≤120, 13,896 triples and 46,104 quads. Numerical optimization retains all selected states across cutoff extension. Improvements diminish, still worse than strongest cusp/backflow pending. Not proof of all CI limits.

Memory and runtime: C1024 423145×153≈64.7m keys (unsharded ~2.85 GB 44-byte key array); largest shard around 8.1m keys (~356MB transient), 5,855,703 non-singleton groups, compact entries 176,672,124 bytes. Exact sharded contraction ~33s, matrix-free 20 steps ~120s. Earlier C576 unsharded keys 30.54m (~1.34GB) and selected C576 ~39.73m (~1.75GB), sharded exact validated. Entire pilot about 10min, hard virtual memory cap 2.8GiB and one CPU. No GPU/external writes.

## Exact replay
```sh
g++ -O3 -std=c++17 contract_shard.cpp -o contract_shard
gzip -dc refined_C1024.txt.gz >refined_C1024.txt
./contract_shard 1024 refined_C1024.txt
cmp contract0.txt C1024_rs0.1.txt
cp contract0.txt replay_rs0.1.txt
python cert_math2d.py replay_rs0.1.txt
```
State rows contain two integer coefficient columns (second always zero) and 18 sorted occupied orbit IDs. Earlier archived exact witnesses also independently reproduce. For direct subset audit decompress refined_selected.txt.gz, compile contract_shard, run audit_subset.py. Rebuild numerical trials optionally:
```sh
g++ -O3 -std=c++17 refine2d.cpp -o refine2d
g++ -O3 -std=c++17 select2d.cpp -o select2d
g++ -O3 -std=c++17 refine_shard.cpp -o refine_shard
python generate2d.py 256 .1 >trial_C256.txt
./refine2d 256 trial_C256.txt 28 1 1 .1 >refined_C256.txt
python generate2d.py 576 .1 256 refined_C256.txt >trial_C576.txt
./refine2d 576 trial_C576.txt 22 1 1 .1 >refined_C576.txt
cp refined_C576.txt parent.txt
./select2d 50 1000 40000 20000 2500 >selected.txt
./refine2d 576 selected.txt 28 1 1 .1 >refined_selected.txt
python generate2d.py 1024 .1 576 refined_selected.txt >trial_C1024.txt
./refine_shard 1024 trial_C1024.txt 20 1 1 .1 >refined_C1024.txt
```
Use archived final rational state for exact replay even if numerical optimization differs at roundoff. Numerical residuals, trial generation and ranking are not required by the exact proof.
