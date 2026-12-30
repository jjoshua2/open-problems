---
item: X-frozen-four
agent: Codex
model: ChatGPT Codex
effort: unknown
kind: check
core_hours: unknown
gain: 18/65 screens, nine potential new rows, zero official records
date: 2026-12-30
index_commit: fdf9a1fbb98998710d94b1295999a2d3720596a5
system: Hchain/chain_{30,50}_O_R{1,1.2,1.4,1.6,1.8,2,2.4,2.8,3.2,3.6}_{ccpvqz,ccpv5z}, Hubbard/chain_24_O_10_8, Hubbard/rectangular-4x8_32_{P,PO}_14_8, J1J2/chain_100_P_{0.1,0.2,0.3,0.4,0.6}, J1J2/square_64_P_{0.45,0.48,0.5,0.52,0.55}, HEG2D/square_{18_P_9_9,26_P_13_13}_{0.1,0.5}, HEG3D/sc_14_P_7_7_{0.1,0.2,0.3,0.4,0.6,0.7,50,100}
method: frozen source coefficients across basis, coupling and density, no target training
prior: X-verifier-large-basis, X-hubbard-4x8-4x12-dmrg, X-blind-triples-hole-paths, chain certificate history
baseline: QMBL df58aa5389c9e530eb998e64b02c34243039e3dc unflagged variational, separate source controls
control: source norms within 1.5e-14 of one, spin and Hubbard dimers and H4 CI check passed
comparison: nine fresh hydrogen gains from 0.295 to 2.324 mHa/atom, six duplicate gas wins, no lattice wins
retry: independent large-basis scoring, hold out an entire chain length including its source training
outcome: mixed
evidence: screen
evaluator: deterministic solver expectations, e3222c25 and 7f57eacc, no standard verifier pair
artifacts: research/frozen-four/README.md and research/frozen-four/predictions.jsonl
branch: research-index
commit: 7f57eaccdfac089fada835837c6d821a9df75496
pr: none
---

# Source training only on four model families

[Study and replay](../research/frozen-four/README.md) · [Each signed gap](../research/frozen-four/comparison.csv) · [Frozen predictions](../research/frozen-four/predictions.jsonl) · [Raw source controls](../research/frozen-four/controls.jsonl)

Started from fdf9a1fb. [Reservation](https://github.com/jjoshua2/open-problems/commit/4d460675225be7a70547847cade0855c30ca8965). The research pin was 248067cf. None of these trials used a verifier pair. CPU-only Xeon Platinum 8573C, binary64, single numerical thread per job. No sampling, burn-in or chains. Block2 seed 431. Total billed CPU time unknown. The prediction file records cumulative seconds within individual source jobs where available. The gas calculation used Node. See [replay.sh](../research/frozen-four/replay.sh) for commands. No change to the accepted entries or official coverage.

The target energies were withheld from the solvers. The operator had seen earlier results. Comparisons used the saved set of 65, with no post-score selection. Each trial passes the screen only if the signed gap (listed minus transferred) exceeds both 1e-7 per site and twice the listed SE. These trial expectations have floating-point and implementation risk even though there is no Monte Carlo error. Hydrogen, gas, Hubbard and spin units are respectively Ha/atom, Ha/electron, t/site and J1/site.

| Attempt | Result and decision |
|---|---|
| Gas, 12 | Scaled the cell without moving any coefficients. All source kinetic-plus-potential replays passed. Six cleared. All six trail our earlier submissions, see [gas comparisons](../research/frozen-four/gas-priors.csv). |
| Spin setup | Empty Hamiltonian on initial dimer and chain construction. Preserving operator order fixed construction. Dimer then gave twice the physical energy. Halved the operator factor and checked −0.75 total before production. |
| Hubbard, 3 | Analytic two-site source at U=7.5 agreed. All three missed at U=8. |
| J1-J2, 10 | The 100-site ring and 8×8 periodic MPS were remeasured at five couplings each. All missed. |
| H30 unrestricted bond sweeps | Two source jobs at R=1.8 and 2.4 exited 137 before any target value. R=2 used the same larger model as 1.8, tracked separately. No large-model value can replace a primary prediction. |
| Hydrogen primary, 40 | Used a reduced singlet pair MPS for all spacings following resource pressure. This is a change to the original source plan. Twelve cleared HF at R=2, 2.4, 2.8. Three H30 QZ states existed unscored. Count only the other nine as fresh candidates. |
| Hydrogen checks | [H4 check](../research/frozen-four/validation.json), translated versus direct integral checks on H50 at R=1 and 1.2 (max difference 1.7e-11 Ha/atom), [saved-source replay](../research/frozen-four/replay.jsonl). |

The target basis changes without a target SCF. The same spacing and atom count entered source training. The narrower claim is transfer of correlation between bases on those geometries. No official submission. Preserve these rows as research-only while the large-basis format is unsupported.

## Additional source comparison

The larger source solve on H30 at R=2 was launched before scoring and completed after the main table was frozen. The [six-sweep SU(2) DMRG run](../research/frozen-four/large.py) reached 80 multiplets. It uses the same radial sources, with a more flexible many-body state and a different localization of the valence space. The two targets already passed with the pair source. They count once. These [extra expectations](../research/frozen-four/supplement.jsonl) have source replay and norm checks only. Run `python large.py 30 2` for this separate comparison.

| Target | Ha/atom | Gain vs HF, mHa/atom | Gain vs pair model, mHa/atom |
|---|---:|---:|---:|
| Hchain/chain_30_O_R2_ccpvqz | -0.546763725563 | 8.1403 | 7.2959 |
| Hchain/chain_30_O_R2_ccpv5z | -0.547013209467 | 8.3314 | 7.2906 |

The change in source quality was much more important here than the choice between target bases. This is a one-geometry observation.
