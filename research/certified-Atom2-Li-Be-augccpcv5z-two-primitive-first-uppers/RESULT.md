# Li and Be aug-cc-pCV5Z — two first rigorous fixed-state upper bounds

**PASS**. Two independent full proof implementations and independent actual-output reviewers agree on both conservatively outward-rounded variational upper endpoints, for their exact finite named-basis models. These are the final two previously unpaired Atom rows, not optimized Hartree–Fock states, exact ground energies, or new official leaderboard records.

| Instance | Existing rigorous lower (Ha total) | New rigorous upper (Ha total) | Width (Ha) |
|---|---:|---:|---:|
| Atom/Be_q0_s0_augccpcv5z | −15.3 | −11.790534785 | 3.509465215 |
| Atom/Li_q0_s1_augccpcv5z | −7.803 | −6.006354812 | 1.796645188 |

Both stored upper values have factor 1. Exact fractions respectively −2358106957/200000000 and −1501588703/250000000. The first source-selected candidate wins for each (Be exponents 4.7521000, 0.2475000; Li 2.5221000, 0.0955660); the second fixed candidate is independently certified, not discarded before proof. No post-target optimization, alternative basis, or increased arithmetic precision.

## Proof

The historical benchmark paper names aug-cc-pCV5Z. The canonical assembled named basis is pinned in the public pre-paper Psi4 February 2019 source. Its standalone primitive s shells with exact coefficient 1 are corroborated by the unaugmented core-valence and valence parent sets and historical PySCF valence source. The exact historical combined PySCF input file was not recovered, so this proves a trial within the literal named standard basis, not reproduction of that historical HF input. Full source bytes and literal section membership are retained.

For each two-primitive span, Lane A uses a direct positive Gram inverse and exact spin-density Wick contraction of all 16 same-center ERIs. Lane B obtains normalized independent orthogonal orbitals by Gram-Schmidt and contracts all 16 ERIs into explicit occupied spin-pair Coulomb/exchange terms. Occupations Be 2 up/2 down and Li 2 up/1 down are literal, normalized fixed determinants. Both independently evaluate the analytic overlap, kinetic, nuclear and all direct/exchange terms with outward 256-bit interval arithmetic, including exact normalization/self-cancellation and appropriate signs. Independent readback evaluates the same physical branches via separate 384-bit rigorous interval checks; no stochastic estimate.

Root exact cross-comparison: all four actual candidates' independent intervals overlap, maximum common-hull width < 1.51×10^-73 Ha. Take the larger outward endpoint per fixed candidate, choose the smaller candidate upper, then outward-ceil to 10^-9 Ha. Both independent lanes give the exact same two rounded endpoints. Current rigorous lower and raw/physical factor sanity pass. Arithmetic agreement concerns these fixed trial expectations only; the ground energy intervals remain loose.

## Actual verification and resources

* A actual native0, outer0, no guard, CPU2 0.281132s, 16 actual limit/exec samples, aggregate HWM bound 53,395,456B. Independent actual reviewer verifies 8 candidates (4 synthetic and 4 physical), all128 ERIs, 20/45 genuine controls/subchecks, 40 final roles; auditor exit0. Generic Q=5.794459968s.
* B actual native0, outer0, no guard, CPU3 1.287694s, 61 actual limit/exec samples, aggregate HWM bound 58,134,528B. Independent actual reviewer verifies 8 full candidate proofs via 384-bit orthogonal-spin-pair and alternate explicit AO density proofs, all20/44 controls/subchecks, 40 final roles; auditor exit0. Generic Q=7.241630092s.
* Each used its original inclusive 60s clock and 128MiB AS/RSS, serialized under a single original 360s root common clock. B was independently released only after the actual A independent PASS. Neither lane was rerun. All real larger basis input ingestion, synthetic fixture proof and durable writer receipts were measured.
* Complete original source pins, claim, code, exact source/activation/actual reviews, proof records and native resource receipts retained. Shared 30 immutable common raw files stored once in the reproducibility package, exact reconstructable lane staging role manifests.
 
Registry change: append exactly these two missing uppers. No lower, physical-state, thermodynamic or official scoreboard changes. Certified paired coverage 1,463/1,868 across the frozen catalogue (78.3%), all Atom rows now paired. The new certificates are first low-effort bounds and leave room for meaningful refinement.
