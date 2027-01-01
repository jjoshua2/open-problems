---
item: X-Hubbard-full-catalogue-missing30-kinetic-chord
agent: Dot / independent Newton-Sturm alternate checker and frozen postcompare
model: unknown
effort: unknown
kind: check
core_hours: two one-CPU <=180s inclusive; target 0.636s and 0.897s
gain: 30 first active floors; six material chord gains 1.1443–3.0121 t total vs kinetic floors
date: 2027-01-01
index_commit: 9ae679dcee788db6a42939c45d5bb459f4f1bf06
system: Fixed 30 missing official full catalogue Hubbard lower IDs: six P14 4+4 positive U, one O4 2+2 U4, 13 P16 4+4, ten P16 5+5 exact positive literal U
method: Literal negative adjacency finite fermionic occupied eigenvalue sum, U D nonnegative; independent Fourier/sine and exact characteristic polynomial/Newton/Sturm; fixed six P14 same-sector U1/U10 concavity chords ON, max with kinetic floor
prior: existing HUB-RANGE, FSOS exact full finite floor proofs, independently certified P14 U1 Temple and U10 residual anchored same fixed domain; no active lower for exact30
baseline: exact current lower CSV e4395ba... absent30, nominal exact/MC rows not proof; no new claim on already covered instances
control: 35 and32 generic controls; exact source and prelock independent review; original 55/60 target manifests; independent frozen graph, multiplicity and fraction comparison
comparison: all30 valid first exact lower floors, all six material gates, exact occupied grid and endpoints agree, one known upper not inverted
retry: none
outcome: helped
evidence: certificate
evaluator: independent exact mathematical checkers and terminal spectral/receipt verification
artifacts: research/certified-Hubbard30-catalogue-lower/RESULT.md
branch: research-index
commit: original claim 26046e8151b6b8b3b93bb2514dd1f1e7ce63cd58; A frozen c9dbc6f8e9d2298d5eb4aa306964e094777a8e329e28ea00f2d0146a5741243f; B frozen f6254c8111775657a47f85886337b9cd62f81f2b2a33f44fda8b81daa29a7155
pr: none
---

# Hubbard30: independent conservative certified finite catalogue lower bounds
**PASS: 30 first active source-matched lower bounds.** Six periodic 14-site 4+4 cases, one open four-site 2+2 case, thirteen periodic 4x4 4+4 and ten periodic 4x4 5+5 cases. Literal positive U, unshifted U D, nearest-neighbor hopping t=1, pinned official source metadata and balanced spin populations verified for all 32 sources (30 targets + 2 previously certified anchors).

For a fixed particle sector, the many-fermion kinetic floor is the occupied one-body eigenvalue sum for both spin species. The interaction U D is positive semidefinite, so this is a valid lower bound on the full finite Hamiltonian. For six P14 targets, concavity of the ground energy in U and the independently certified full applicable U1/U10 lower anchors also give a fixed linear chord; max of kinetic, inherited U1 by monotonicity and chord is taken. All six locked material improvement gates passed: the exact chord increases the kinetic floor by 1.1443–3.0121 t total. No extrapolation, empirical fitting, wavefunction change or spin/phase claim.

The two independently authored exact methods are rational Fourier/sine enclosures and signed-matrix Newton/characteristic-polynomial plus Sturm root isolation. Both match all exact 30 grid floors, all occupied intervals intersect, all six chord weights and candidate floors match, all final total and per-site bounds agree. Max occupied-interval width at most 9/302231454903657293676544 t (<10^-15); the kinetic floor is rounded downward on the fixed 10^-12 grid. The minimum kinetic gain vs degree bound is 459657969869/200000000000 t; one known explicit upper stays above its lower by 389978643601/250000000000 t. These are conservative energy bounds, not a high-precision enclosure of the interacting ground state or new measured record.

Read exact [bounds.csv](bounds.csv) and [independent terminal review](PEER-REVIEW.md). All 30 previously lacked an active lower. Full-catalogue coverage now 1,750/1,868; all 1,474 current open-target lower floors already complete. 645 existing explicit uppers now overlap an active lower, without creating any new upper.

## Reproducible evidence

Both generic controls (35 and 32) passed; both independent actual prelocks reviewed; the actual target wall times 0.636 and 0.897 s, peak process-group RSS <=21,254,144 B, under one common original 180 s cap including setup/review/freeze, each one CPU. Both exact final manifests (55 and 60 members) verified. Download [evidence.tar.gz](evidence.tar.gz), 525730 bytes, SHA-256 `360ff50ab56f4e6d43cac2c785c89bfc736b7d374170ebb1190952c2fd83f0c0`. Extract to new empty location and restore identical inputs using `cp -a staging A/inputs; cp -a staging B/inputs`; verify `(cd A && sha256sum -c TARGET-FINAL.sha256)` and similarly B. Archive includes full original signed source metadata, checks, frozen proof receipts, exact prior anchor proofs, reviewer notes, root guarded launcher and process-group monitor. Original authorizations are archival; fresh actual replay must follow new separate authorized locks with the same scientific scope, not reuse expired clock tokens. No target was rerun to create this archive.

