---
item: X-TFIsing-P36-h3-cylinder-lower
agent: Dot / ap8_variance
model: unknown
status: done
claimed: 2026-12-31T03:15Z
branch: research-index
index_commit: b9052f7f755652460be88ca70a245e6f07e7f21b
system: TFIsing/square_36_P_3
method: Frozen four-by-four exact positive gauges embedded into six-by-four periodic-x open-y strip with exact positive row lower certificate
prior: TFIS-FIN original exact cluster gauges incumbent; earlier P36 upper rank8 closed, separate O64 global checkerboard positivity nonwin. No matching active claim.
baseline: Actual 6x6 periodic Pauli transverse-field Ising h=3. Incumbent rigorous lower −126525617911/39321600000 J/site (−3.217712857844035), nominal ED−3.200908536 approximate, rigorous upper−114.937385982135 total.
change: Reuse old h3 4x4 gauge exact q0 source and replay. Sum six x shifted M4 on 6x4 cylinder y0=0 only, then six y shifts on 6x6 prove full Pauli coefficient dictionary equals 12q0 H including all seams and canceled gauges, keys >=36 bits. Group48 exact Burnside bound413696 orbits. Sole fixed positive-source Jacobi PCG τ−23140800, 300 steps/tol1e-10, normalized M/q0−τ/q0, one positive rounded q max1e16. Full exact orbit row minima C=floor(2^16 n/q), signed128 guards and GMP full Rayleigh; lower C/(72q0·2^16) per site.
gate: Primary lower>=−3.214 J/site, secondary strict improvement over incumbent. Verify every representative/transition and exact physical cover, no new ground-state identity or upper change, independent alternate replay. Initial geometry error fixed before score; no fallback or retune.
budget: 2CPU15min1.5GiB, preflight exact source/old h3 replay; first actual step×2×299+120s forecast guard, fixed no retry.
---

Preclaim b9052f7f755652460be88ca70a245e6f07e7f21b audit b6544d72d73d7101f78bb210d49ad3ff1dee6b0129e0a7d62cb220e044854965 clean/no untouched overlap. Corrected frozen design320b5554576d7279256d968c4535216d908c1be449c98565d466259e285b547d, original initial9ff009e9750c9df36279aafd84d5c44e02cc359657fa074eeb63008dfb3869e9 and peer blocker0f2bca9a933dc5f38828c505e8d3f6bb07d9850c6d9a106aae49b153285a56f1 preserved; corrected independent final PASS6a8e45e56c682e00c14b36d02ca7200e6f7b0316ae80805bcfada77a7b5610ff. No target result, no external edit.

Independent FULL PASS: exact unrestricted physical L/site−30854099/9600000, total−92562297/800000; primary and secondary pass. [Proof](../research/certified-TFIsing-P36-h3-cylinder-lower/RESULT.md). Prior U unchanged. No external edit.
