# X-j1j2-honeycomb98-cpu (checkpoint 2026-12-26 20:55 ET)

Target: `J1J2/honeycomb-7x7_98_P_0.2`. Energies per site, S.S units.

Bars: QMBL listed -0.4538 (VMC). Merged entry on upstream/main, LatticeViT with Marshall sign (PR #70): -0.45394058317443(6.7e-6).

## State

Marshall-signed projected pair state, psi = (-1)^{up spins on odd sites = sublattice B} det f(up, down), times two exact Lanczos steps (polynomial factor, k = 1e-9). The C++ sampler's local energy of the bare det f equals the verifier's local energy of the Marshall-signed state (checked to 1e-12 on dressed configurations).

f is translation invariant and symmetric, f(i, j) = f(j, i) (99 parameters with the singlet condition, 74 with inversion as well), started from the honeycomb Fermi sea with a staggered field 0.3 and trained by stochastic reconfiguration.

Code: `code/`, copied from `research/x-j1j2-sq144-sq256-lef/code` on branch hubbard-x-j1j2-sq144-sq256-lef-20261225, with honeycomb additions `hc.py`, `fithc.py`, `twohc.py`, `measure2hc.py`, and honeycomb bonds in `entry/make_entry.py`.

## Own sampling, direct, of the two-step state

Host (trained f, no factor): -0.452552(126) (ts) and -0.452478(87) (tsp).

| host | seed | samples/chain x chains | E/site | Hill (k = sqrt n) |
|---|---|---|---|---|
| ts (99 par.) + 2 steps | 11 | 150 x 32 | -0.453896(35) | 2.55 |
| ts + 2 steps | 22 | 150 x 32 | -0.453899(75) | 2.41 (one chain with repeated -0.3555 outliers) |
| tsp (74 par.) + 2 steps | 11 | 150 x 32 | -0.454011(31) | 2.58 |
| tsp + 2 steps | 22 | 150 x 32 | -0.453979(49) | 2.91 |
| tsp + 2 steps | 33 | 600 x 32 | -0.453999(35) | 2.01 |
| tsp + 2 steps | 44 | 600 x 32 | -0.454020(28) | 2.23 |

tsp two-step state, inverse-variance pool of seeds 33 and 44: -0.4540121(216), 3.31 SE below the LatticeViT entry and 9.8 SE below the listed -0.4538.
Pool of all four tsp seeds: -0.4540080(167), 4.04 SE below LatticeViT.

Translations-only host (196 parameters) trained from the ts state: host -0.452546(86); two steps reweighted -0.454097(70), held-out -0.453845. Not measured directly.

## Package

`entry_hc/`: state.npz (JAX, `jax:state.py:build`), state.bin + libfast.so (C++), configs.npz. JAX vs C++ max log|psi| difference 2.3e-13; chain of 200 exchanges max 1.5e-9, no sign differences. Dressed local energy vs v1.14.3 connected elements: max difference 1.1e-12 (total S.S).

research-stable 2.4 probe / logpsi-check / score: not run yet; the verifier slot was held by the square_256_P_0.6 score.

## Translations-only host, direct (added 21:04 ET)

| seed | samples/chain x chains | E/site | Hill |
|---|---|---|---|
| 55 | 600 x 32 | -0.454043(25) | 2.38 |
| 66 | 600 x 32 | -0.453970(39) | 2.50 |

Pool: -0.4540224(209), 3.91 SE below LatticeViT. Seed 66 stored-start half -0.453878(58) vs random-start half -0.454063(43). Not packaged; the packaged state is the tsp one.

Verifier checks queued behind /tmp/op_verify.lock (verify_hc.sh): probe C++, logpsi-check C++, probe JAX, score C++ seed 1, 8192 samples.

## Wrap-up 2026-12-26 21:08 ET

research-stable 2.4 probe, logpsi-check and score have not run. `verify_hc.sh` is still queued on /tmp/op_verify.lock behind the square_256_P_0.6 and square_196_P_0.6 scores. Its outputs will be in `/workspace/x_j1j2_honeycomb98/entry_hc/rs24/`. No sampling jobs of this line are running. Claim `claims/X-j1j2-honeycomb98-cpu.md` was pushed to fork research-index as 13447886 from a temporary clone, so `/workspace/hubbard/research-index` was not touched.
