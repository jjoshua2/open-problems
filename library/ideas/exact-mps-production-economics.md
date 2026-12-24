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

**Calibration numbers (2026-12-24, measured this campaign):**

- yiannosste's tJ rectangular-6x8 (48 sites) entry: bond dimension 600, production 656 s on 3 threads, their verification contraction 3,274 s on 1 thread — verification cost dominates production cost once states are converged, by a factor of five here.
- The verifier's hard limits: 48 GB peak memory, 2,000 Tflop for the <H> contraction. By its own cost model, tJ rows at chi 1500-2000 are still verifiable at 96 sites (400-1,000 Tflop) — the binding production constraint on CPUs is DMRG time, not the verifier.
- chi-scaling of DMRG wall time is the production price: roughly n x chi^3. Extrapolating the 656 s point: chi 1500 on 80 tJ sites is about 5 hours on 3-6 threads.
- Competition convergence levels on open J1J2 squares (2026-12-23): Marvin He's TeNPy entries at chi 2048; Q-19's spin-symmetric entries at 800 multiplets = chi 3,468 effective, beating chi 2048 by only 3.75e-4 per site at 10x10 J2 0.7 — open-square DMRG at 100 sites is nearly converged at chi 2000+, and the remaining margins are thin. Unfrustrated or weakly frustrated rows converge even faster. The expensive rows are the frustrated ones (J2 near 0.5) and the doped tJ rows, where neither chi 2000 nor multiplets 800 are close.
- TeNPy 1.1.1 supports only Abelian symmetries (Sz, parity) — no SU(2) multiplets. Non-Abelian symmetry is the incumbent advantage of the Q-19 block2 line: roughly a factor of 2-4 in effective chi at fixed cost on spin-isotropic models.

**Not tried yet:** spin-symmetric block2 vs TeNPy on the same row, head to head at fixed wall time (the Q-19 threads use block2, E-137/#160-164 use TeNPy).

**Other problems** (our inference, not tested): the same per-class structure decides HEG targeting — a cell whose variational best is already tight against its projected best is a bad use of optimization time no matter how weak the variational method looks.
