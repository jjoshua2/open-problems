# QMBL campaign status — audit snapshot of 2026-12-19, revised after competitor overlay

This is the human dashboard for the CPU-first QMBL campaign. It is reconstructed from the saved `open-problems.json` snapshot, the 65-open-PR audit, the verifier checkout, and the December research branches. It is not an official QMBL page; refresh the live API and PR state before acting.

## Same-day research update — 2026-12-19 afternoon

The afternoon compute push materially changed the priorities:

- **Impurity is no longer just plausible; the exact-MPS route is validated end-to-end.** The prototype Impurity MPO has maximum bond dimension only 22, passes independent TeNPy energy/variance checks for plain and spin-orbit cases, and a full-size TB-DMFT_9 chi100 MPS was exact-scored twice with sigma0 and combined as verified/claim_ready. It is not a record at chi100. chi400sz is only 8.88e-7 total above the forkTPS bar; non-sector chi800 is only 3.01e-9 above it. The sector-conserving chi800sz run finished in only 960 s at -112.90428524069625; exact contraction confirms -112.90428524069655, so chi800 is definitively 3.011e-9 total above the forkTPS bar and is not a record; two independent-seed lean exact scores of the real file combine as verified/claim_ready with empty problems, proving the deterministic packaging mechanics. Rather than spend an hour on redundant chi800 perfect-sampling/variance checks, chi1200sz production was started immediately and a watcher will convert/score it. The exported non-SOC tensors are exactly real despite complex128 storage; float64 conversion halves disk and produced the same exact energy while cutting the chi800 contraction from 83.8 s to 29.7 s under load.
- **The old two-seed HEG branch artifacts do not validate the current capped submissions.** They used uncapped adapters (`state_ext.py`, `state_ext_lean.py`, `state_ext_nj.py`), not `capped/state_ext_nbf.py`; see `experiments/heg-evidence-audit/capped-provenance-audit.csv`. Capped re-verification is still required.
- **Four HEG2D square18 no-bar rows now have entrant-side verified first-state candidates** from a self-contained plane-wave Hartree-Fock determinant: rs0.1, rs0.5, rs1 and rs2. These are weak, easily beaten baselines, but they are valid two-seed 65536-sample candidates with empty problem lists. The original empty-parameter checkpoint concern is solved: a parametric k-point checkpoint passes the official isolated logpsi-check with zero discrepancy, and both square26 no-bar rows are now also entrant-side verified first-state candidates: rs0.1 = 45.98376932802192 +- 0.011851708/electron and rs0.5 = 0.8687449377451952 +- 0.002370342/electron, each with agreement 0.348 sigma and empty problems. Thus six distinct HEG2D no-bar instances have local candidates; a continuous nice-priority parametric lane is rerunning/extending the series.
- **The 384-site Hubbard first-state row is measurable on CPU.** Even a constant-amplitude probe at 8192 samples passes R-hat in 107 s under load, implying roughly half an hour per full seed on one constrained core. A scalar Gutzwiller scan reaches about -0.20/site near g2; exact 3x3 high-filling scans independently confirm a finite optimum near g2, while stronger-g short scans fail convergence gates and are not trusted. Full two-seed g2 verification is running: completed and combined: both seeds pass/qualified at full 131,072-sample budget, combined -0.1989187767 +/- 0.000170820/site, agreement 0.13 sigma, verified/claim_ready/first_state_candidate with empty problems. **This is a local claim-ready candidate on the only frozen-v1 no-bar opening.** It is a weak constant-Gutzwiller foothold, not durable physics — any correlated competitor state beats it — but it is valid evidence. The queue automatically advanced: capped square21 re-verification and the chain22 RHF lane are now running on the freed cores.
- **The independent Lanczos correctness core passes** on a 3x3 Hubbard cluster, but it is still only mechanics; the efficient determinant-update host state is the real research task.
- **The constant-Gutzwiller/lanczos lattice physics is now quantitatively decomposed** (physics.md sections 7.x): exact 3x3-cluster analysis shows the record-foothold constant-Gutzwiller state captures 64% of the constant-state correlation gap but is blind to sign structure; exact Krylov measurement shows Lanczos steps close the residual geometrically (~0.75x per step) with overlap growing — BUT the 2+2 control proves Krylov spaces never leave the starting symmetry sector (energy converges while overlap stays exactly zero). Practical law: ansatz structure first (right sector/nodes), Lanczos steps simulate exactly the un-modeled residual. This is the quantitative core of the physics-first ordering for the lattice program.
- **chain_22 R1.8 STO-6G RHF is a local claim-ready first-state candidate** (two seeds, 131072 samples each, both pass, E/site -0.5255764288638238). Weak foothold as expected; the other three chain22 rows are in the verification queue.
- **Plain UHF is not a useful Hchain upgrade.** Explicit spin-broken UHF collapses back to RHF on all four chain22 rows, so correlation is essential. The newly elevated route is a Cholesky-factorised hydrogen-chain MPO for DMRG/exact MPS contraction, potentially avoiding the very expensive host-state Monte Carlo representation.

## Physics layer

The consolidated physics-hypothesis register — what is established, what is rejected, and the ranked open questions — now lives in [physics.md](physics.md). Headline: the HEG branches really are a physics-first program (kernel-derived backflow transfers with zero new labels; pure fits fail every prospective transfer test), while the lattice/chemistry lines are still numerics lines. The single highest-leverage open problem is the compression/cusp question: it converts the HEG validation debt from a statistics problem into a physics problem with a known analytic answer.

## First frozen-v1 record candidate — 2026-12-19 14:40

**Impurity/TB-DMFT_9 chi1200sz exact-MPS combines as verified/claim_ready/new_record=true**: energy -112.90428524413696 deterministic, margin 4.296e-10 below the forkTPS bar, zero sigma, exact agreement between independent contractions, empty problems. chi1600sz production was started for robustness, then **cancelled by analysis**: the chi400/800/1200 convergence series improves 255x per step (superalgebraic), extrapolating to within ~1e-11 of exact at chi1200 — further scaling is margin insurance, not physics. Direct measurement of the ground-state entanglement profile (physics.md section 8) confirms it: chi272 suffices for 1e-6 accuracy, the impurity block is nearly maximally entangled, the band-edge bath orbitals are inert spectators, and the entropy collapse coincides exactly with the hybridization-strength collapse. The real leverage is chain ordering/topology — forkTPS matched this accuracy at bond dimension 310 versus our chain-ordered ~1200 — and a controlled ordering probe (|V|-descending vs reversed control at fixed chi400) is running. Compute redirected to TB-DMFT-SOC_9 chi800 (second frozen-v1 impurity row). Remaining blockers before submission: upstream the Impurity-MPO verifier patch, public checkpoint hosting (~823 MB real-valued HDF5), metadata/README/log packaging. This is the first frozen-v1 record mathematics of the campaign — not yet an official record.

## SOTA push — 2026-12-19 evening

**Submissions now public** (all CI green): PR82 Impurity/TB-DMFT_9 chi1200 exact-MPS record; PR84 Impurity/TB-DMFT-SOC_9 chi800 record (artifact upload integrity since verified: correct size, valid HDF5 at the public URL, sha256 65d8558a...); PR85 Hubbard rect384 constant-Gutzwiller first state; PR86 eight HEG2D plane-wave first states; PR88 schema proposal adding framework `det` (unblocks Hchain determinant submissions). Verifier PR3 (Impurity MPO route) remains the external blocker for the Impurity rows.

**Bath-size scaling — key physics result**: TB-DMFT_19 chi400 ground state peak entanglement 3.06 nats vs size9's 3.43 — impurity entanglement saturates with bath refinement (physics.md 8.6). The entangled region widens with participant count, so chi grows weakly, but cost scales ~linearly in sites at fixed chi: the 119/309 rows are days-not-months. chi800 size19 production running (cores 16-19) with exact-score watcher armed.

**Slater x Gutzwiller lattice state built and validated** (physics.md 8.5): free-fermion determinant x scalar Gutzwiller. Exact-enumeration sign validation to 2.4e-15; on 3x3 nf4+4 at the optimal g=1.5 it reaches -0.574/site vs constant-Gutzwiller -0.209 and exact -0.809. Full two-seed verification on rect384 launched 16:39 (cores 8-15, ~6h/seed overnight — naive determinant cost ~10s/sample; the rank-1-update kernel is the known 1000x fix if the ansatz proves out). If it beats -0.199, PR85 gets upgraded.

**Schema gap found**: `det` is verifier-native since v1.10 but missing from the metadata schema enum — chain22 RHF rows (4 verified first-state candidates) are blocked on it; PR88 proposes the one-line fix.

**Running overnight, all watched**: SOC chi1200 margin run (due ~19:30, watcher armed for exact-score x2 + combine + gzip compression); size19 chi800 (watcher armed); SG rect384 verification (self-combining); vdesc-60sw ordering-dynamics test (cores 6-7); sc66 HEG3D seeds (slow — 66-electron all-electron Metropolis on contended cores).

**Compute note**: this box has an RTX 5090 (currently 99% busy with other work) but the jax venv is CPU-only. CUDA jaxlib would accelerate all jax verification 10-100x — worth installing when the GPU frees. Also: unconstrained numpy/tenpy analysis jobs spiked load to 54 and nearly stalled everything — all analysis jobs must be thread-limited (OMP_NUM_THREADS) going forward.

## Ground rules that shape the campaign

1. **A leaderboard record requires a verified entry.** An entrant energy must be below the live best variational target by more than two combined standard deviations. Entries can be visible while unverified, but count only after the maintainer's two independent measurements pass and agree.
2. **The target is read live at verification**, not merely the value frozen in `targets/v1.json`.
3. **If there is no live variational bar, the first valid verified state is a first-state record.** Quality still matters for keeping the record, but there is no numerical incumbent to beat.
4. Projected, extrapolated, approximate and literature reference rows are useful scientific context but are not variational upper bounds and cannot themselves set records.
5. Resource assumption: **up to 8 CPU threads, 128 GB RAM, sustained for weeks**. GPU use is optional future acceleration, not a dependency. Eight threads continuously available are about 1,344 CPU-thread-hours per week, so method development and validation can proceed in parallel, but large neural/continuum runs need triage.

## Executive summary

- **Confirmed published user records: 0.** None of the user's 39 open PRs is merged. All currently published entries are patunz entries.
- **Pending user portfolio:** 39 open PRs, each on a distinct instance: 30 HEG2D, 6 HEG3D, 2 TFIsing exact-table states, 1 tJ state.
- **None of the user's pending claims is in frozen v1.** Frozen v1 contains no HEG, tJ or Hchain instances. Thus the current portfolio can produce expanded-leaderboard records but does not yet attack the official frozen benchmark.
- **Validation debt is the central HEG issue.** Of the 39 pending user rows, 30 are one-seed 4096-sample light verifier estimates whose R-hat gate failed, 6 are reweighted estimates with no direct full-state verifier energy, and only 3 have entrant-side two-seed verification.
- **Competitor activity increased sharply.** There are 65 unique open PRs: jjoshua2 39, alkaplan 11, OleSpjeldnas/scidis 9, Yiannosste 3, Marvin-He 1, tzerweck 1, patunz 1. Multi-instance PRs give 85 open overlay rows.
- **Frozen v1 is no longer mostly empty.** Of 149 live frozen targets, 130 remain open with no pending entry, 15 have pending competitor entries, 3 have published incumbents, and only 1 remains a no-bar first-state target.
- **The only frozen-v1 first-state target is now `Hubbard/rectangular-8x48_384_P_176_8`.** The formerly attractive `Hubbard/square_64_P_14_4`, `Hubbard/square_36_P_24_4`, `J1J2/square_256_P_0.45` and `J1J2/square_256_P_0.52` first-state/near-first-state opportunities are occupied by competitor PRs.
- **There are still 28 uncontested no-bar first-state targets globally**, but 27 are expanded-only: 8 HEG2D, 7 HEG3D and 12 Hchain. The one frozen first-state target is the 384-site Hubbard row above.
- **Best newly identified frozen-v1 CPU niche: Impurity.** All 8 rows are frozen, verifier-supported and entry-free. The verifier's own TeNPy DMRG cross-check at bond dimension 400 lands within about 1 microhartree total of the size9 forkTPS bars after roughly 10 minutes. That makes the energy/convergence audit very concrete, but ordinary sampled evaluation of a chi-hundreds MPS is likely CPU-prohibitive; exact-MPS verifier support or a compressed fast representation is the missing record path. A rough directed-channel estimate suggests size9 chi400-800 exact contractions are only single-digit to tens of Tflop with low-GB memory, so the exact-MPS route is computationally plausible once the complex Kanamori/hybridisation MPO is implemented. Because the forkTPS bars have no tabulated uncertainty and exact-MPS entrant energies are deterministic, the verifier's tie rule means even a small strictly lower contraction can count when both target and entrant uncertainties are zero.
- **Best untried method gaps: Lanczos steps, tensor networks, and public-checkpoint continuation.** Competitors have already demonstrated all three. The user has exact-ED experience and strong HEG machinery, but no reusable lattice Lanczos/DMRG pipeline and no lattice checkpoint-continuation program.
- **Exact diagonalization has been scientifically useful but does not count as records.** Eight user-computed exact rows are incorporated into QMBL and close their instances; those were expanded-universe rows, not frozen-v1 targets.

## Official frozen v1 versus the expanded leaderboard

`targets/v1.json` froze 153 targets from QMBL v0.4.0 on 2026-10-08:

| model | frozen count |
|---|---:|
| J1J2 | 67 |
| Hubbard | 54 |
| Heisenberg | 22 |
| Impurity | 8 |
| TFIsing | 2 |

Four are no longer live open targets because exact or effectively exact references were later added: Heisenberg chain200 open/periodic, J1J2 square36 J2=0.45, and TFIsing square144 open h=3. Thus **149 frozen-v1 targets remain live**, all verifier-measurable in the saved snapshot.

Frozen-v1 status after the competitor overlay:

| status | count |
|---|---:|
| open, no pending entry in overlay | 130 |
| pending competitor | 15 |
| published incumbent | 3 |
| first-state open | 1 |
| total live frozen targets | 149 |

Frozen-v1 open counts by model:

| model | open | pending competitor | published incumbent | first-state open | total live |
|---|---:|---:|---:|---:|---:|
| J1J2 | 60 | 3 | 3 | 0 | 66 |
| Hubbard | 42 | 11 | 0 | 1 | 54 |
| Heisenberg | 19 | 1 | 0 | 0 | 20 |
| Impurity | 8 | 0 | 0 | 0 | 8 |
| TFIsing | 1 | 0 | 0 | 0 | 1 |

**Strategic implication:** the expanded leaderboard still offers many quick HEG/Hchain records, but the frozen-v1 benchmark is dominated by periodic lattice spin and fermion models. A credible long-term campaign needs both: cheap expanded-scope first states and a frozen-v1 lattice/tensor-network program.

## Current user submissions and evidence quality

| validation class | open user PRs | interpretation |
|---|---:|---|
| entrant-verified two seeds | 3 | TFIsing PR67/68 and tJ PR64; stronger evidence, though TFIsing has scoring edge cases and tJ is contested |
| light official 4096-sample one-seed, R-hat fail | 30 | most HEG2D/HEG3D rows; maintainer full-budget measurement may pass, but these are not converged entrant-side proofs |
| reweighted estimate, no direct verifier score | 6 | large-cell transfer rows PR53-57/63; highest evidence risk |

Additional caveats:

- Five periodic-field rows disclose failure of the separate uniform-random compression stress even though equilibrated compressed-start audits passed: PR43/44/45/49/51.
- PR78/79 have independent direct-VMC estimates higher than the verifier light estimates.
- PR56/63 at 113/114 electrons sit on top of the unresolved kinetic-identity discrepancy. PR63 is also marginal statistically: nominal improvement only about 2.9 combined sigma with a large uncertainty and low ESS.
- PR64 tJ is entrant-verified and 11.06 sigma over the old bar, but scidis PR61 reports `-0.6633667` versus the user's `-0.6458404` per site. If both are verified, the scidis state would displace it.
- TFIsing chain8 h=0.5 is only about 2.65×10⁻⁶ per site below the listed QITE-type reference in TFIsing energy units; h=2 has a larger margin, but null/missing literature uncertainties interact with scoring conventions.
- No open user PR is a no-bar first-state target. The portfolio instead attacks literature bars or patunz incumbents.

## Competitor landscape

### alkaplan — strongest frozen-v1 Hubbard threat

Eleven open PRs (27-37), trained/measured on H100 GPUs, with official-verifier two-seed local runs reported as `claim_ready`:

- NeuralHubbard Pfaffian/backflow rows: `Hubbard/square_36_P_12_4`, `square_64_P_14_4`, `square_64_P_22_4`, `square_64_P_25_4`, `square_64_P_25_8`, `square_64_P_28_4`, `square_36_P_24_4`.
- stripe Slater-Jastrow-backflow/BdG rows on rectangular 6x48 Hubbard: fillings 120/126/132 at U=8 and 126 at U=12.
- Several entries use C4v symmetry projection and one Lanczos step. Reported margins are often 3-25 combined sigma.
- Released code/checkpoints are permissively licensed, so the same methods can be studied and continued, but directly duplicating occupied rows is wasteful.

### OleSpjeldnas / scidis — Lanczos and pair-state methods

Nine open PRs (58-62, 70-73), generally cheaper-looking JAX/NetKet/Colab-style calculations:

- Hubbard pair/Slater states plus Lanczos on square36/square64 rows.
- tJ projected pair + two Lanczos steps on `tJ/square_64_P_h8_J0.4`, currently well below the user's pending entry.
- J1J2 Dirac spin-liquid/CNN/D4-equivariant Marshall states, including frozen `square_256_P_0.52`.
- Hchain chain20 DMRG host-state entry, demonstrating the export path needed for hydrogen chains.
- Code is public at `OleSpjeldnas/scidis-discoveries` under MIT.

### tzerweck / jquesnelle — circular ResNet + attention spin NQS

PR25 transcribes three strong jquesnelle states:

- `Heisenberg/triangular_144_P` at `-0.5514765` per site.
- `J1J2/square_144_P_0.45` at `-0.5093189`.
- `J1J2/square_256_P_0.45` at `-0.5088627`.

The architecture is a translation-invariant circular 3x3 ResNet with one attention layer. Public Apache-2.0 checkpoints exist. The triangular144 training cost was reported as only about 1.46 B200 GPU-hours, but CPU reproduction is still expensive. The square144 checkpoint is especially interesting for continuation to adjacent J2 values because those frozen rows remain open.

### Other competitors

- **patunz PR2:** entrant-verified two-seed SJB state on `HEG2D/square_26_P_13_13_1`, showing HEG is no longer completely competitor-quiet.
- **Yiannosste:** GCNN sign-prefactor entries in Heisenberg/J1J2/Shastry-Sutherland and DMRG MPS entries in open J1J2/tJ.
- **Marvin-He:** TeNPy DMRG on seven open-boundary square J1J2 instances. These open-boundary J1J2 rows are expanded-only, not frozen v1.

## Expanded-universe model audit

Counts are live expanded-universe targets in the 2026-12-19 snapshot. “Competitor instances” counts unique instances with at least one pending competitor entry, including overlaps between competitors. “First” means uncontested no-bar first-state targets after removing rows with pending competitor entries.

| model | targets | verifier-supported | frozen-v1 live | user pending instances | competitor-pending instances | uncontested first-state targets | campaign interpretation |
|---|---:|---:|---:|---:|---:|---:|---|
| HEG2D | 73 | 73 | 0 | 30 | 1 | 8 | familiar infrastructure, high validation debt, large whitespace |
| HEG3D | 249 | 249 | 0 | 6 | 0 | 7 | huge whitespace; sc14 cheap, large cells costly |
| Hchain | 210 | 158 | 0 | 0 | 1 | 12 | no user program; easy first-state footholds, strong upgrade path |
| Hubbard | 119 | 118 | 54 | 0 | 11 | 1 | largest frozen-v1 family; no user variational program yet |
| J1J2 | 97 | 91 | 66 | 0 | 14 | 0 | core frozen-v1 family; neural/Lanczos continuation needed |
| Heisenberg | 46 | 44 | 20 | 0 | 2 | 0 | strong incumbents; selective opportunities only |
| TFIsing | 26 | 26 | 1 | 2 | 0 | 0 | user exact-table pending on chain8; square400 frozen target hard |
| tJ | 10 | 10 | 0 | 1 | 3 | 0 | existing AGP implementation reusable; Lanczos urgent |
| ShastrySutherland | 9 | 9 | 0 | 0 | 1 | 0 | no user work; strong bars, selective only |
| Hsheet | 3 | 3 | 0 | 0 | 0 | 0 | tiny continuum systems but strong FermiNet bars |
| Impurity | 8 | 8 | 8 | 0 | 0 | 0 | untouched frozen-v1 niche; best small-size CPU audit target |
| Holstein | 29 | 0 | 0 | 0 | 0 | 0 | user has strong ED assets but verifier unsupported |
| Atom/Molecule/QDot2D/HubbardHolstein/Solid/BoseHubbard | 557 | 0 | 0 | 0 | 0 | 0 | verifier expansion required before official entries |

## HEG2D coverage matrix

Legend: `p` patunz published incumbent; `U` user pending, no published entry; `B` both patunz incumbent and user pending; `F` no-bar first-state target; `.` open target with a literature bar; `-` no target.

```text
row           0.1  0.5    1    2    5   10   20   30   40   50   75
t16 16+0        -    -    -    -    -    -    -    .    -    -    -
s18 9+9         F    F    F    F    -    -    -    -    -    -    -
s21 21+0        -    -    -    -    p    p    B    B    B    -    U
s26 13+13       F    F    .    -    p    B    B    B    -    U    -
s37 37+0        -    -    -    -    .    B    B    B    U    -    U
s42 21+21       F    F    p    -    p    p    B    B    -    U    -
s57 57+0        -    -    -    -    .    U    U    .    .    -    .
s58 29+29       -    -    .    -    .    U    U    U    -    U    -
s69 69+0        -    -    -    -    .    U    .    .    .    -    .
s74 37+37       -    -    .    -    U    U    U    U    -    U    -
s90 45+45       -    -    -    -    -    -    -    .    -    -    -
t91 91+0        -    -    -    -    -    -    -    .    .    -    -
s113 113+0      -    -    -    -    .    U    .    .    .    -    .
s114 57+57      -    -    .    -    .    U    .    .    -    .    -
t169 169+0      -    -    -    -    -    -    -    .    -    -    -
```

Immediate HEG2D facts:

- The eight `F` cells are uncontested first-state targets and use small/medium system sizes, but they are expanded-only.
- patunz PR2 occupies the literature-bar row at square26 rs1, so HEG2D is no longer competitor-free.
- User coverage is concentrated at rs5-75 and mostly square cells; triangular cells are almost untouched.
- Large-cell transfer cannot be treated as reliable until the compression and kinetic-identity questions are resolved.

## HEG3D landscape

- All 249 targets are verifier-supported.
- patunz has 27 published first states: 20 sc14 radii plus selected sc38/sc54 cells.
- The user has 6 pending sc14 entries at rs30/40/60/70/80/90, all against patunz published first states.
- Missing sc14 radii with no user pending entry: rs0.5, 1, 2, 5, 10, 15, 20, 50, 100. rs50 is especially conspicuous because it lies inside the demonstrated rs30-90 correction interval.
- Uncontested no-bar first-state cells: `fcc_54 rs2`, `sc_66 rs2`, `fcc_102 rs2`, `sc_114 rs0.5`, `sc_114 rs2`, `fcc_178 rs2`, `fcc_226 rs2`.
- The unified periodic-field compression caveat applies: equilibrated compression audits pass, but the separate uniform-random 0.85 stress fails for all six unified states; in some cases the baseline also fails, so the meaning is unresolved rather than automatically fatal.

## What has already been tried

The detailed machine-readable inventory is in `ideas.csv`, `experiment-log.csv` and `coverage-matrix.csv`; branch provenance is in `branches.csv`. The short version:

### Positive or pending continuum HEG ideas

- patunz-style SJB checkpoint reuse and transfer
- capped extended SJB, neural Jastrow, Coulomb backflow
- explicit O(N²) angular three-body Jastrow
- spin-resolved three-body terms
- cross-width/bispectrum/quartic four-body extensions
- AGP singlet-pairing backflow
- bounded periodic-field local corrections
- unified 93-parameter 3D periodic fields
- 3D spin/charge/momentum modes, higher-shell backflow and charge bispectrum
- size/spin/density transfer, tangent density transfer, reciprocal/quarter corrections, Gaussian/flat wavelength corrections
- joint stochastic reconfiguration and checkpoint averaging
- compression/trapping audits as a necessary validation layer

### Positive lattice/ED results

- full exact diagonalization of small TFIsing/Heisenberg systems
- matrix-factorized Lanczos ED for 4x4 Hubbard
- symmetry-sector Lanczos for 6x6 J1-J2
- exact lookup-table TFIsing states
- Marshall-sign RBM at 6x6 J1-J2, scientifically useful but now redundant because the exact row closed that target
- Gutzwiller-projected d-wave AGP + stripe channels + hole/spin Jastrow + local three/four-body correlators in tJ
- converged truncated-boson ED for many Holstein chains, currently unusable for entries because verifier support is absent

### Important negative or constrained results

- uncapped backflow-displacement squared terms failed compression and caused withdrawals
- scalar `m=0` three-body terms failed compression and were deliberately omitted
- nine early HEG2D neural/extended estimates were suspended because local sampling missed compressed configurations
- copying full parameter vectors or shell counts across 2D/3D failed
- spin-cost zeta^4 scaling was rejected prospectively at N=50
- single-power density transfer/scaling was inadequate
- direct long-jump density transfer had overlap failures
- uniform-compression and equilibrated compression tests sometimes disagree; compression screening is necessary but not yet a complete validity proof

## Highest-value untried directions, revised

1. **Impurity size9 DMRG + exact-MPS verifier path.** Completely uncontested frozen-v1 niche and CPU-native for the DMRG audit. First reproduce the verifier cross-check and scan bond dimension; in parallel prototype an upstream-quality Impurity MPO extension, because high-chi MPS Monte Carlo scoring is likely infeasible while exact contraction looks computationally plausible.
2. **Compiled Lanczos-step corrections on lattice states.** Competitor-proven in tJ, Hubbard and J1J2. Especially important: scidis's 708-byte compiled two-Lanczos-step Hubbard state scored 262k samples in only about 0.15 A100-hour, and its explicit 4x4 signed-path correctness test passes on CPU with relative errors below about 5e-15. A local batch benchmark gives a model-evaluation lower bound of about 3 CPU-hours for two square36 measurement seeds on 8 constrained cores, so measurement is feasible even though training remains the larger cost. This is the most CPU-credible lattice method if independently reimplemented.
3. **Public-checkpoint continuation.** Use permissively licensed HEG, NeuralHubbard and circular ResNet/attention checkpoints as starting points rather than training blindly. This is already core HEG practice and is now the fastest credible lattice catch-up route.
4. **Reusable tensor-network/DMRG pipeline.** Useful in TFIsing, open J1J2/tJ, Hchain and Impurity. Hydrogen and Impurity need a host-state amplitude evaluator because verifier `mps` files are refused there.
5. **Hubbard variational states.** 42 frozen rows remain open, but alkaplan/scidis are ahead. Use exact 4x4 ED as correctness tests, then transfer public Pfaffian/stripe methods to uncontested fillings/geometries.
6. **Periodic spin-model continuation.** Prefer compact translation/D4/spin-flip-equivariant Marshall CNNs over attention networks where accuracy permits; a square256 compact-CNN benchmark gives a model-evaluation lower bound of about 4.8 CPU-hours for two 65k-sample seeds, so measurement is feasible. Circular ResNet checkpoints are still useful warm starts but are much heavier. J1J2 has 60 open frozen rows; square144 adjacent-J2 continuation is the most concrete start.
7. **First-state footholds in HEG/Hchain.** Expanded-scope but cheap. HEG uses familiar machinery; Hchain can start with verifier-native determinants and then be upgraded.
8. **Verifier support for Holstein/bosonic lattice models.** High leverage but upstream-dependent. User already has many converged Holstein ED energies.
9. **Moving nodes/orbital dressing in HEG.** Positive research exists, but should wait until the validation harness is trustworthy.

## Recommended campaign sequencing

These are not strict dependencies; the point is to use the 8-thread budget without letting one long calculation starve method development.

### Track A — evidence conversion and cheap expanded-scope wins

- Allocate part of the CPU budget to full two-seed verification/direct sampling of the smallest pending HEG states.
- In parallel, adapt existing HEG2D machinery to the eight high-density no-bar cells.
- Start verifier-native Hchain determinant footholds only if raw expanded-leaderboard record count matters; they are scientifically thin and vulnerable.
- Do not scale large-cell HEG transfer further until the kinetic/compression screen is predeclared and understood.

### Track B — frozen-v1 CPU moat

- Run the Impurity size9 DMRG convergence audit immediately; it is the cheapest concrete frozen-v1 test.
- Build exact Lanczos-step machinery first on the existing tJ implementation, validating on small exact systems.
- Compact scidis CNN measurement cost is now benchmarked as CPU-feasible; next test training/continuation at square144 rather than blind large-system training.
- The MIT scidis compiled two-Lanczos-step implementation now passes small-cluster correctness and CPU measurement-cost checks; use it as the lightweight reference point before considering heavier NeuralHubbard/Pfaffian training.
- Treat `Hubbard/rectangular-8x48_384_P_176_8` as a feasibility experiment, not an assumed cheap first-state win: 384 sites and 352 electrons are expensive even for measurement.

### Track C — selective infrastructure

- Implement a small MPS/DMRG prototype and validate it on solved open-boundary spin systems before attacking TFIsing square400 or open J1J2 gaps.
- Build the MPS-amplitude host-state layer where sampling cost permits (especially Hchain); for Impurity prioritize exact-MPS verifier support or a compressed fast representation instead.
- Consider verifier support for Holstein only after at least one frozen-v1 lattice method is working, unless upstream support looks unusually easy.
- Defer Hsheet/continuum molecular neural VMC until cheaper record surface is exhausted.

## Immediate next actions

1. Refresh live API/PR state and rerun `build_tracker.py` before choosing targets; competitor coverage can change quickly.
2. Start full verification of the cheapest pending HEG states and record results in `submissions-overlay.csv`.
3. Prototype the high-density HEG2D first-state series at square18 rs0.1.
4. TeNPy reproduction of `tests/xcheck_impurity_tenpy.py` at chi400 now passes on TB-DMFT_9; finish the running chi800 scan, then cover SOC/chi1600 as needed and prototype the verifier MPO extension.
5. The scidis small-cluster Lanczos correctness test passes on CPU and square36 measurement cost is feasible; next independently implement one Lanczos step against ED and test training cost on an uncontested Hubbard row.
6. Benchmark CPU evaluation cost of the public circular ResNet/attention checkpoint and NeuralHubbard checkpoint before committing to either lattice program.
7. Decide the campaign objective explicitly: raw expanded-leaderboard record count, frozen-v1 performance, or a mixed portfolio. The recommended strategy is mixed, with multiweek investment weighted toward frozen-v1 methods.
