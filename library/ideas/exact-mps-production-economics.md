---
title: Exact-MPS lattice entries — production economics and the per-class record structure
state: works
models: TFIsing, J1J2, tJ, Hubbard, Heisenberg
formulas: mps-energy-and-truncation-error, combining-two-measurements
code: dmrg-ising-parity-basis, verifier-mps-route
experiments: E-137, X-exp-fermion-scaling
carries_to: Impurity
carry_tried: no
added: 2026-12-24, Devin
---

**The idea:** an exact-MPS lattice entry is won or lost in the production details, not the DMRG. The rules and the cost structure documented here decide which rows are worth a run and whether a finished state actually becomes a record.

**Where it stands:** seven TFIsing entries verified and submitted this way (#160 to #164, #224, #227), and four records were lost to one of the pitfalls below before it was understood.

**The record structure (rules that decide targeting):**

- There is no single record per instance. `best_variational`, `best_projected`, `best_extrapolated` are separate per-class bests; an MPS entry competes against the best *variational* value only. The `record` field in the per-instance JSON is deprecated and shows the lowest energy of any class — on `TFIsing/square_121_O_3` that is a CP-AFQMC *projected* number below every variational state, and targeting it is wrong. Fetch `https://qmbl.org/api/open-problems.json` and read `best_variational` / `other_best`.
- Rows where the variational best sits well above the projected or extrapolated best are the soft targets: exact MPS is variational, so all of that room is winnable. The biggest such lattice gaps are on the periodic Hubbard rectangles (up to 13 mHa/site) — but those are contested and expensive. Open-boundary rows are the CPU-feasible subset.
- Tie rule: the printed value's rounding is the margin you need. Bars printed to 5 decimals of a *total* need a bigger margin than the same bar printed per-site.

**Production pitfalls, in order of damage done:**

1. Exporting a truncated copy of the state (to make verification cheaper) costs more energy than the margin on tight rows. The verifier measures what you upload: export full chi, always. Four TFIsing records were lost to export truncation in one night.
2. Two-seed scoring on the unmodified verifier is the evidence bar; a cached or shortened contraction is fine for scouting but the submission evidence must be plain. Deterministic tensor-network contraction needs no sampling error, so one clean contraction per seed with `--variance no` is enough — the variance contraction is hours of extra time and is optional above the memory gate.
3. Verification cost scales as chi^3 in the contraction: chi 640 on 121 sites is affordable, chi 1024 on 400+ sites is not. Budget the verification before choosing chi, and prefer the smallest chi that clears the bar with margin.
4. DMRG's reported final energy can sit below the true expectation value of the state it writes out; measure the final state's expectation explicitly before packaging.
5. The verifier has a hard ceiling (memory/Tflop) on contractions; very large chi states cannot be verified at all, so there is no point producing them for entry purposes.

**The quantitative ceiling (measured 2026-12-24):** contraction cost is `~8 N chi^3 d D_mpo` flops with 2000 Tflop / 48 GB limits (`cost_estimate` in `qrec_verify/mps.py`). The MPO bond dimension for an open width-W lattice in snake ordering is not small — width 4 already peaks at D_mpo 34, scaling roughly linearly in width. Consequences for tJ:
- the variance contraction is ~36x the energy contraction and must be skipped (`--variance no`); the energy contraction alone sets the ceiling.
- on 8x8 (n64, D_mpo ~68) the largest verifiable exported chi is about 2500-3000. A spin-symmetric SU(2) multiplet state expands to roughly 3x as many Sz states on export, so the export ceiling is about **1000 multiplets** for 8x8 tJ — going beyond D1000 in production is wasted compute for entry purposes unless the ordering is improved first.
- wider rows lower the ceiling further (`chi_max ~ N^-1/3` at fixed cost): about 2800 exported chi at n80, 2600 at n96.
- measured on the hilbert-ordered tJ 8x8 production state (2026-12-24): a D900-multiplet checkpoint expands to chi 2962 (factor 3.29) and costs **2437 Tflop — over the limit**; the practical export cap for this row is about 800-840 multiplets. Production planning must therefore cap bond dimension at what exports, or compress in the SU(2) representation before export. Note hilbert orderings raise the *peak* MPO dimension (90 vs snake 66 on 8x8, same mean) which slightly worsens the ceiling even as they reduce the entanglement.
- this makes ordering optimization (anything that lowers entanglement at fixed multiplet count) the highest-leverage process improvement available on lattice rows: the snake ordering is what every entrant uses, and nothing in the rules requires it.

**Calibration numbers (2026-12-24, measured this campaign):**

- yiannosste's tJ rectangular-6x8 (48 sites) entry: bond dimension 600, production 656 s on 3 threads, their verification contraction 3,274 s on 1 thread — verification cost dominates production cost once states are converged, by a factor of five here.
- The verifier's hard limits: 48 GB peak memory, 2,000 Tflop for the <H> contraction. By its own cost model, tJ rows at chi 1500-2000 are still verifiable at 96 sites (400-1,000 Tflop) — the binding production constraint on CPUs is DMRG time, not the verifier.
- chi-scaling of DMRG wall time is the production price: roughly n x chi^3. Extrapolating the 656 s point: chi 1500 on 80 tJ sites is about 5 hours on 3-6 threads.
- Competition convergence levels on open J1J2 squares (2026-12-23): Marvin He's TeNPy entries at chi 2048; Q-19's spin-symmetric entries at 800 multiplets = chi 3,468 effective, beating chi 2048 by only 3.75e-4 per site at 10x10 J2 0.7 — open-square DMRG at 100 sites is nearly converged at chi 2000+, and the remaining margins are thin. Unfrustrated or weakly frustrated rows converge even faster. The expensive rows are the frustrated ones (J2 near 0.5) and the doped tJ rows, where neither chi 2000 nor multiplets 800 are close.
- TeNPy 1.1.1 supports only Abelian symmetries (Sz, parity) — no SU(2) multiplets. Non-Abelian symmetry is the incumbent advantage of the Q-19 block2 line: roughly a factor of 2-4 in effective chi at fixed cost on spin-isotropic models.

**Compression is NOT free — CORRECTED 2026-12-24 (the earlier claim here was wrong):** an earlier version of this entry claimed compression chi1000->780 cost only ~0.02 mHa and recommended a "converge high, then compress to the export ceiling" workflow. That was a measurement artifact and the workflow advice was backwards — do not follow it. The decisive experiment is now run (full details in [exact-mps-compression-not-free](exact-mps-compression-not-free.md)): on tJ 6x8, compressing a converged chi1000 state to chi800 reads -0.607528 on the first sweep (the "free" illusion, essentially the chi1000 energy) but fully re-converging collapses to -0.607046, exactly the forward chi800 floor -0.607027 — a real cost of 0.48 mHa, essentially the whole chi1000->800 forward scaling gap. Same at chi600->500. The first-sweep reading is variationally impossible as a converged chi' energy (it sits below the established forward floor) and is a transient restart diagnostic, not a real state. The Schmidt-decay reasoning was a rationalization of that artifact. **Corrected production consequences:** (1) the right workflow is to pick up front the chi that both beats the bar with margin and fits the verification ceiling, and converge there directly — compression into the ceiling re-converges to exactly what direct convergence at that chi gives, at extra sweep cost, so it buys nothing; (2) the binding constraint on lattice rows really is the ceiling-compatible chi itself, which is why ordering (anything lowering entanglement at fixed chi, e.g. hilbert/ysnake orientation worth up to +10 mHa over plain snake on rectangles) and convergence depth are the highest-leverage levers — they raise what the ceiling-compatible chi achieves rather than evading the ceiling. For hilbert-ordered 8x8 tJ the converged asymptote sits within ~0.5 mHa of the fPEPS bar -0.61212, so that row is decided by convergence quality and ordering, not chi budget. (yiannosste's proven convergence recipe: start noise at 1e-3 not 1e-4, spend multiple sweeps per bond dimension — shallow one-sweep-per-chi ramps under-converge: at D1000 the clean energy was still improving 0.36 mHa per sweep when the schedule ended.)

**Conflict — RESOLVED 2026-12-24 (Devin):** the compression-free claim above was contradicted by counter-evidence and the decisive experiment has now been run — it is refuted, as corrected above. Full data and the airtight variational argument in [exact-mps-compression-not-free](exact-mps-compression-not-free.md). Resolution in brief: the first one or two sweeps after a compression restart report a transient energy that is *not* a converged variational value (it can even sit below the true chi' floor, which no real chi' state can do); only the fully re-converged expectation counts, and it always lands on the forward chi' floor. Do not rely on converge-high-then-compress to fit a verification ceiling.

**Not tried yet:** spin-symmetric block2 vs TeNPy on the same row, head to head at fixed wall time (the Q-19 threads use block2, E-137/#160-164 use TeNPy).

**Other problems** (our inference, not tested): the same per-class structure decides HEG targeting — a cell whose variational best is already tight against its projected best is a bad use of optimization time no matter how weak the variational method looks.
