# Atom11 scalar ccECP p-shell narrow final prospective binding v2

Preserves parent design SHA95107e0c9f7952c13bee3687b4f3368a9cb02ec1ad9fd1ca1dc92d1d6a77db83, all 11 literal rows, a=1/16, scalar Hamiltonian, formula, no coefficient optimization, material gate ≥8 of 11 U<0, interval width≤1e-8 Ha, total factor1 and outward 1e-10 tick. Oxygen standard scalar convention confirmed by independently reviewed prior lower archive; source remains exact. Only source fixture, control and capacity interfaces are made fully deterministic. No target arithmetic, reservation or execution.

## Closed source ingress

Actual exact JSON object keys {model,lattice,n_sites,n_electrons,boundary,instance_id,params,rows}; params keys {element,Z,charge,N_up,N_dn,basis,variant,core_electrons}; rows list (no optional coverage or other metadata on any of the 11 literal files). Duplicate JSON keys or nonfinite tokens fail, integer metadata strict type int excluding bool, literal model Atom/lattice atom/O/n_sites1, n_electrons=N_up+N_dn=Z-core_electrons, charge0, basis none, scalar variant exact per fixed ID (O without 'from PySCF', others with), element/Z/core/spin and ID exact immutable roster. Read and authenticate independent main/pin raw bytes (max measured 3837 UTF8 bytes), exact Git-blob SHA1 and SHA256, equal twins, exact roster metadata. Do not evaluate rows energies; only validate list type/hash. Coefficient raw file roles exact upstream v2.13.0 and v2.15.0 (v2.14.0 metadata also agreed), all whole-file bytes and section SHA parent design. Parse text case-insensitive valid channel S/s and P/p, ul, one element/core header per section with no duplicate channels, all row terms three fields exact decimal/fraction, n integer {1,2,3}, β>0, signed c. Preserve every row and original order, including repeated n. Absence of P correction is permitted only for fixed B,C,N,O,F,Ne and not a malformed Al,Si,P,S,Cl source. Exact expected section digest and closed ordered header/term census by authenticated reference; missing/extra terms, unknown channels, numeric columns, invalid powers or coefficient source divergence fail. Source validation caller receives expected literal roster record and explicit synthetic flag only from phase; no inference from mutated ID. Fixed target never accepts synthetic source.

## Two unrelated generic fixtures (exact, no discretionary choice)

Canonical source fixture object compact sorted-key ASCII JSON followed by LF, rows=[{"padding":"x"*4096}], formed with exactly above keys and literals:
1. ID Atom/UNRELATED-X_q0_s0_none_ccecp, element X, Z10, core2, N_up=4,N_dn=4,n_electrons=8, variant ccECP (Annaberdiyev et al.), from PySCF, charge0. Both twins byte equal, independent exact digests and synthetic roster.
2. ID Atom/UNRELATED-Y_q0_s3_none_ccecp, element Y, Z7, core2, N_up=4,N_dn=1,n_electrons=5, other fields identical. Fixed occupations all4 both for X, up4/down1 for Y. These cover maximum N and fully occupied p set and maximum requested highest-weight spin. No synthetic energy gate used as a substitute for arithmetic proof.

Synthetic fixed coefficient whole-file ASCII (two identical twin roles in generic combined durable raw artifact; parser accepts comments and standard ECP header), LF each line:
```
# UNRELATED SYNTHETIC SCALAR TABLE
ECP
X nelec 2
X ul
1 2 8
1 3 -1/2
2 4 -3
2 5 1/4
3 1 2
3 6 -1/8
X S
2 3 1
3 2 -1/4
X P
1 4 1/2
2 7 -1/8
Y nelec 2
Y ul
1 2 5
1 3 -1/2
2 4 -3
2 5 1/4
3 1 2
3 6 -1/8
Y S
2 3 1
3 2 -1/4
Y P
1 4 1/2
2 7 -1/8
```
In actual fixture serialization replace exact displayed rational strings with terminating decimal literals: -1/2→-0.5, 1/4→0.25, -1/8→-0.125, -1/4→-0.25, 1/2→0.5. Append one final comment line '# '+20000 ASCII 'x' and LF (no changes within extracted element sections; comments do not count as terms). Complete coefficient raw bytes exceed actual 18873. Caller synthetic exact expected channels both ul/s/p and term census 6/2/2, repeated n retained. Synthetic fixture β/c and source parameters are unrelated to actual literal rows (no target coefficient reuse). Use fixed a=1/16 in generic full proof as well.

## Mandatory fixed ordered 40 control labels and actual shared predicates

1. S_NORM — actual orbital normalization formula encloses exactly1.
2. P_NORM — actual p norm exactly1 for all3.
3. SP_PARITY_ZERO — all s/p overlaps exact0.
4. P_CROSS_ZERO — unlike p Cartesian directions exact0.
5. S_KINETIC — exact3a/2.
6. P_KINETIC — exact5a/2.
7. RADIAL_ZERO_S — shared radial(k=0,β=0,l=0) exactly1.
8. RADIAL_ZERO_P — shared radial(k=0,β=0,l=1) exactly1.
9. RADIAL_COULOMB_S — exact2√(2a/π).
10. RADIAL_COULOMB_P — exact(4/3)√(2a/π).
11. RADIAL_POWER_MINUS1 — independent half-integer gamma recurrence for synthetic β=2,l=1,n=1.
12. RADIAL_POWER_0 — independent half-integer gamma recurrence β=4,l=0,n=2.
13. RADIAL_POWER_PLUS1 — independent integer gamma recurrence β=1,l=1,n=3.
14. LOCAL_TERM_SIGN — actual signed local term with synthetic c=-3 must equal negative enclosing radial factor; reversed sign mutant rejected by exact oracle.
15. SEMILOCAL_S_CHANNEL — actual synthetic s one-body sums local+S only, test wrong P gate.
16. SEMILOCAL_P_CHANNEL — actual p one-body sums local+P only, test wrong S gate.
17. MISSING_CHANNEL_POLICY — synthetic expected P present yet omitted P fails; a separately expected absent-P fixture formed from Y with P removed and matching expected channel census passes, same parser with no fallback target policy.
18. REPEATED_LOCAL_POWER — actual complete six local terms; dropping second n=1 with recomputed isolated test source hash/expected correct census fails correct census.
19. BAD_POWER — n=0 mutation fails before radial.
20. BAD_BETA — β=0 coefficient mutation fails before proof (analytic radial diagnostic β=0 allowed separately).
21. BAD_CHANNEL — unknown D header mutation fails closed channel parser.
22. BAD_COLUMNS — append extra 0 coefficient column fails scalar row schema.
23. WRONG_CORE — coefficient X header nelec3 mutation fails source/element core.
24. JSS — exact 2√(a/π) coefficient.
25. JPP — all3 exact (49/60)J_ss.
26. COULOMB_PERMUTATION — full256 coefficients obey (ab|cd)=(ba|cd)=(cd|ab) exactly.
27. COULOMB_ODD — exact parity-zero for (ss|sp_x).
28. EXCHANGE_POSITIVE — actual (p_x p_y|p_x p_y) nonnegative, direct sign control with flipped exchange rejected.
29. UNORDERED_PAIR_CENSUS — X28 total and12 same spin; Y10 total and6 same spin; duplicated/reversed pair mutant rejected.
30. CROSS_SPIN_NO_EXCHANGE — exact unlike-spin s-s pair subtracts no exchange, wrong cross-spin exchange fails oracle.
31. HIGHEST_SPIN — Y down subset up, S_z=3/2; invalid non-prefix/down orbital mutation rejected.
32. WRONG_PAIR_FACTOR — factor2 mutant on shared exact toy pair sum rejected.
33. SOURCE_TWIN — one twin byte changed, fails twin equality.
34. SOURCE_DIGEST — equal mutated twins with old digests fails exact digest.
35. SOURCE_MODEL — mutated model, refreshed twin hash, fails literal model.
36. SOURCE_BASIS — mutated finite basis, refreshed digest, fails literal basis.
37. SOURCE_SPIN — changed typed N_up with refreshed digest, fails fixed spin/count.
38. SOURCE_EXTRA_FIELD — coverage=[] injected with refreshed digest, fails closed key set.
39. SOURCE_SCALAR_VARIANT — appended ' SOC' variant with refreshed digest fails exact scalar/no SOC requirement.
40. LOWER_AND_STORAGE_GATE — independently exact synthetic interval tests ceiling tick sign, L≤U, factor1: U upper −1/3 gives ceil(-1/3×10^10)/10^10 = -3333333333/10000000000, L=-1 passes; L=0 fails lower sanity; upper=0 fails negative material; storage factor2 mutation fails.

These are actual shared production-source/checker controls, no logical tautologies or skipping; every label appears once in fixed order and negative tests identify the specified gate (not arbitrary exception). If implementation needs a separate oracle helper or exact intermediate error labels, freeze and independently review before any generic run; no new optional controls or outcome-driven changes. Full proof raw on both X/Y in generic, with every occupied one-body term, 256 complete orbital coefficient table, full unordered pair records, analytic normalized spin/occupation, exact source/coeff readback and directed interval. For fixture 17 absent channel variant has synthetic-only expected census, never changes actual fixed target roster.

## Independent arithmetic, durable timing and live gate

A uses integer rational polynomial midpoint/difference moments and 192-bit dyadic outward sqrt via isqrt; π 100 alternating terms in each Machin atan(1/5), atan(1/239), rigorous next-term tail. B uses Laplace tilted covariance Wick polynomial and independent rational bisection sqrt at 200-bit dyadic grid, π=4[atan(1/2)+atan(1/3)] with 192 alternating terms each and directed next-term remainder (atan addition exact). Both exact rational finite sums and interval endpoint products/divisions, no uncontrolled library transcendentals/rounding. Recompute exact gamma integer/half-integer recurrence, direct/exchange coefficient rational multiples √(a/π). Both complete exact arrays and scalar bounds independently compared. Valid enclosure width≤1e-8 Ha and fixed outward total tick as parent; no physical target score before separate authorization.

Generic exact two native raw roles GENERIC.json and GENERIC-PILOT.json, latter contains both raw source strings main/pin and full padded coefficient twin strings, synthetic roster/digests, complete proof rows. Write durable fixed writer (open exclusive, flush fsync, close, reread complete bytes/hash check); **after writing**, measure separate real disk read/hash/parse for each source main/pin and coefficient twin from artifact (not in-memory-only), proof and durable full writer timings recorded positive integer ns. Keep full original generic controls elapsed in actual native 60s gate, qualification Q=2*(11 max proof_ns +22 max ingress_ns +11 max writer_ns)+10s as original; ingress_ns conservatively includes full real source + coefficient read/hash/parse for a pair of twins, writer_ns full combined durable raw writer repeated as per row conservative. Generic root independently verifies exact source/fixture raw role hashes/caps, sufficient combined headroom, separate fixed target120s; original common600s and both independent review/target gates unchanged. AS/RSS128MiB, scratch16MiB, evidence14MiB; freeze projected evidence from max full row ×11, exact summary reserve65536, and abort rather than truncate. No retime, no reused qualification. Actual source/target/transport code not written or executed. 
