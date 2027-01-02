# Five stronger molecular lower bounds by same-model continuum restriction

**Independent documentary PASS, five strict lower-bound improvements.** No new continuum solver was run. The exact existing three continuum certificates had previously been independently mathematically replayed; two new independent documentary review lanes verified those actual archived proofs and the identical target Hamiltonian metadata. The finite Gaussian basis restricts the continuum domain, so the certified continuum lower bound applies to the matching finite-basis instance. This changes no upper endpoint, catalogue coverage, scored record, or claim of a ground-state solution.

## Exact result

| Named-basis target | Old physical lower (Ha/e) | New physical lower (Ha/e) | Gain (Ha/e) |
|---|---:|---:|---:|
| LiH aug-cc-pCV5Z | -3.907495606095 | -2.6153042893865 | 1.2921913167085 |
| LiH aug-cc-pCVQZ | -3.907495606095 | -2.6153042893865 | 1.2921913167085 |
| CH4 aug-cc-pCV5Z | -12.78800694307997 | -6.8791823772075 | approximately 5.908824565872 |
| CH4 aug-cc-pCVQZ | -12.78800694307997 | -6.8791823772075 | approximately 5.908824565872 |
| Li2 aug-cc-pCV5Z | -3.717532396632833 | -3.274032889362 | approximately 0.443499507271 |

The old CH4 decimals are approximate; [exact fractions and all storage-total values](transfer.json) are authoritative. Li2 QZ is excluded because its existing active lower bound is stronger than the continuum donor. The same lower restriction is not valid in the reverse direction, and an arbitrary continuum trial upper does not transfer to a finite basis.

## Proof

For a fixed-nucleus nonrelativistic all-electron Coulomb Hamiltonian with the same nuclear positions, charges, electron count and fixed spin populations, let the continuum form on the corresponding antisymmetric sector be (h). Every Gaussian orbital in the literal named basis belongs to the one-electron form domain; every corresponding normalized antisymmetric finite-basis combination belongs to the same many-electron continuum form domain. Therefore
$$
\inf_{\psi\in V_{\mathrm{finite}},\|\psi\|=1}h[\psi] \geq \inf_{\psi\in V_{\mathrm{continuum}},\|\psi\|=1}h[\psi] \geq L_{\mathrm{continuum}}.
$$
The full nuclear repulsion is already included in each donor certificate, and is not added again. All models are neutral open all-electron molecules with the same literal geometry, no ECP/CPP, no mass/recoil change. Storage total divided by actual electron number (4 LiH, 10 CH4, 6 Li2) gives physical per-electron lower.

Exact donor sources and immutable underlying actual proof/audit packages:
- **LiH** continuum `HLi-R3.015_q0_s0_none`, N4 and 2+2 spins, H at origin and Li 3.015 a0 on z. Source Git `bb6aa18f8d057249c35cd2ca1334be6996c28f61`. Prior [heteronuclear45 certificate and independent replay](https://github.com/jjoshua2/open-problems/tree/60e7aa071dc40481edb31181265d974e40dab4fc/research/certified-molecule-squared-radius-hetero45), 45/139 exact proofs, raw lower (-5230608578773/500000000000) Ha. Complete underlying author and independent archive checksums 91/7 verified.
- **CH4** continuum `CH4-g622e3f_q0_s0_none`, N10 and 5+5 spins, carbon origin and four literal tetrahedral hydrogen positions with components ±1.18886 a0. Source Git `81f29e4ff8c1cc22bc828c03840cac762b539475`. Prior [multicenter3 certificate and independent 18-rank, 3-row actual replay](https://github.com/jjoshua2/open-problems/tree/60e7aa071dc40481edb31181265d974e40dab4fc/research/certified-molecule-squared-radius-multicenter3), raw lower (-2751672950883/40000000000) Ha. Whole author/independent archives and all 25/7 member checksums verified.
- **Li2** continuum `Li2-R5.051_q0_s0_none`, N6 and 3+3 spins, Li separation 5.051 a0. Source Git `54d86f9ac51ed6074babd044d1acd7236bd52fe7`. Prior [homonuclear72 certificate and independent actual replay](https://github.com/jjoshua2/open-problems/tree/0e5d637df2ec15e7767b0343f9fc02237f1daded/research/certified-molecule-squared-radius-homonuclear72), 72/214 exact proofs, raw lower (-4911049334043/250000000000) Ha. Original archive complete 101 regular members (100 checksummed), and all seven independent archive members authenticated.

These proofs are reused through the exact domain inclusion argument, not rerun or attributed as a new continuum solve.

## Fresh documentary and registration checks

Official sources were independently re-fetched from frozen main `f2283a201671bef7c400e7f188434dd687e2d278` and immutable pins `8f93cdc52874c5da118c520485f6ce9b5d2eda16` and `05ae8fd7ab5a4e4baf336d4f658590397ecec1fc`. Both independent reviewers compared complete bytes and literal Hamiltonian parameters/sector ([LiH review](LiH-INDEPENDENT-REVIEW.md), [CH4/Li2 review](CH4-Li2-INDEPENDENT-REVIEW.md)); source/byte/SHA inventory and per-row fractions are in [transfer.json](transfer.json). The actual root [check_transfer.py](check_transfer.py) passed all nine source identities, exact basis-only metadata equality, five strict lower improvements, current upper sanity and four negative controls (geometry mismatch, spin mismatch, ECP marker, Li2 QZ nonwin). No target Hamiltonian was numerically evaluated.

- LiH prospective SHA `290995bbae0c423dbe43101bb000597401398bf86bcaecc501ab2ee6ef8c5d8d`, separate independent review SHA `60a4c866050098bd05dd0aa407c27994112c37a4ae312593f6f14f74b10bb88f`.
- CH4/Li2 prospective SHA `3ff875c6fc9848dff95e9e9ef28a7ad18c94bb1885376ad06c345eb4d5845c4f`, separate independent review SHA `fc89cbef663b92f30dafdd1834e3ddd549fb9bebe103477c6593d0ad47a7eed4`.
- Root comparator source SHA `8d92e7f34902f4029bc504490560dc0271b39da26616654a48300b49209e9af8`; actual exact output SHA `f879e1c8dc2d5ebd564fbc4e11885cf070351820e3c0c2452fd557781db43c39`.

To reproduce the source-only comparison, use the nine literal JSON files at the official frozen source paths from the manifest, and repository lower/upper file versions at the preclaim commit [9f2634ef](https://github.com/jjoshua2/open-problems/tree/9f2634ef1f8161bb5da4d43229f373f3f2e70f29). Supply those files to `python3 -B check_transfer.py --sources SOURCES --lower BEST_CERTIFIED_LOWER_BOUNDS.csv --upper CERTIFIED_FINITE_VARIATIONAL_UPPERS.md --out TRANSFER.json` (where `SOURCES` is a directory with each source basename). The [root final ownership and registry audit](REGISTRY-AUDIT.json) closes the reviewers' pending current-owner and comparator conditions. The authoritative lower ledger has five appended certificate rows; the unchanged repository generator recomputed the exact CSV: 1,868 active cases, 6,406 ledger rows. Exact comparison against the previous snapshot found only the five expected improving endpoints, all 1,863 other physical and total endpoints and all 1,868 storage factors identical. Upper bounds and 1,517 paired cases are unchanged.
