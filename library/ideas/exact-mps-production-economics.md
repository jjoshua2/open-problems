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

**Compression is nearly free — the ceiling binds less than the raw numbers suggest (2026-12-24, measured):** the decisive production experiment. The hilbert-ordered 8x8 tJ state converged to D1000 multiplets at E/site -0.61197 was compressed down to the exportable 780 multiplets by warm-start continuation sweeps: the first compressed sweep already read -0.61195, i.e. **the chi 1000 -> 780 compression cost only ~0.02 mHa**, not the ~2-3 mHa that the forward chi-ramp increments (D900->D1000 gained +1.3 mHa) would naively imply. The reason: a converged state's Schmidt spectrum at the interior bonds has already decayed well before the cap, so truncation discards almost no weight — the forward increments measure convergence-in-progress, not reversible chi-value. Two production consequences: (1) the right workflow is converge high, then compress to the export ceiling — do NOT cap production chi at the export ceiling and converge there directly, because the high-chi exploration finds a better basin at negligible cost; (2) the binding constraint on lattice rows is therefore NOT compression but the converged energy itself — for hilbert-ordered 8x8 tJ that asymptote sits within ~0.5 mHa of the fPEPS bar -0.61212, so the row is decided by convergence quality and ordering, not by chi budget. This elevates two levers above raw chi: ordering (hilbert, worth +10 mHa over snake here) and convergence depth (yiannosste's proven recipe starts noise at 1e-3 not 1e-4 and spends multiple sweeps per bond dimension — shallow one-sweep-per-chi ramps under-converge: at D1000 the clean energy was still improving 0.36 mHa per sweep when the schedule ended).

**Conflict — measured counter-evidence, needs a decisive experiment (2026-12-24, Devin):** the "compression is nearly free" conclusion above rests on the *first* sweep after compression. On tJ 6x8 (ysnake), compressing a converged chi600 state to chi500 reads -0.606290 on the first sweep (looks free) but **fully re-converging at chi500 settles to -0.605835, exactly the forward-converged chi500 floor** — i.e. compression cost the whole chi600->chi500 scaling difference. The variational bound is airtight: the forward chi' floor is the minimum over chi' states, so no compressed chi' state can sit below it. "Compression is free" can therefore only hold where the forward ramp badly under-converges each chi (so the forward floor is not the true floor). The two claims are reconciled only by measuring the *fully re-converged* compressed energy against an independent thorough forward convergence at the same chi — see [exact-mps-compression-not-free](exact-mps-compression-not-free.md). Until that is run, do not rely on converge-high-then-compress to fit a verification ceiling.

**Not tried yet:** spin-symmetric block2 vs TeNPy on the same row, head to head at fixed wall time (the Q-19 threads use block2, E-137/#160-164 use TeNPy).

**Other problems** (our inference, not tested): the same per-class structure decides HEG targeting — a cell whose variational best is already tight against its projected best is a bad use of optimization time no matter how weak the variational method looks.
