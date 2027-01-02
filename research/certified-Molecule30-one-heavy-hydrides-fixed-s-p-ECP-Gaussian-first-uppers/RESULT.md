# Thirty neutral one-heavy scalar ECP hydride first certified variational upper bounds

The 30 fixed literal hydrides BH3, BeH2, CH4, ClH, FH, H2O, H2S, H3N, H3P and H4Si, each under BFD, ccECP, and Stuttgart scalar pseudopotential, now have first explicit rigorous physical upper inequalities. Both independent full target proof lanes and independent full actual read-only mathematics audits passed on all 30, all strictly negative. The correct molecular total energy is in Hartree; the shared registry uses exact per-electron normalization with storage factor N. These are not exact physical ground energies, molecular binding, chemical accuracy, or new official leaderboard records.

## New reusable mathematical shortcut

The same fixed normalized single-heavy-center s/p Gaussian determinant used for prior atomic proofs is admissible for these literal molecules without introducing multicenter overlaps or four-center electron repulsion. Let the Gaussian density exponent be γ=2a, displacement r from the heavy center to an all-electron hydrogen, t=γ|r|², and F_k the Boys function. For one hydrogen, the s-orbital Coulomb moment is 2√(γ/π) F₀(t). The directional p_j orbital moment is

```
2√(γ/π) [F₀(t) − F₁(t) + 2γ r_j² F₂(t)].
```

Lane A derives this by differentiating the normalized Gaussian Coulomb integral and Lane B independently by completing the square in the Laplace integral. All literal displaced hydrogen attractions, all heavy-H and H-H positive nuclear terms, effective scalar ECP signed radial terms and electron-electron direct/exchange expectations are included. Raw decimal geometry and independently verified binary64 values are enclosed together by directed coordinate intervals. No orbital parameters were optimized.

## Certified total molecular upper bounds in Hartree

The exact 10-decimal upward endpoints below are conservative numerical inequalities on the actual trial state, not physical estimates of how strongly the molecule binds.

| Literal geometry | BFD total Ha | ccECP total Ha | Stuttgart total Ha |
|---|---:|---:|---:|
| BH3-cccbdbexp | -1.7844747442 | -1.7744692579 | -1.7702564004 |
| BeH2-cccbdbexp | -0.9300566550 | -0.9460426987 | -0.9338709731 |
| CH4-g622e3f | -1.8247873253 | -1.7881690487 | -1.8163693581 |
| ClH-R2.40864 | -8.6104010263 | -8.5623649670 | -8.6061596175 |
| FH-R1.7325 | -7.9063379536 | -7.9004156033 | -7.8925761689 |
| H2O-cccbdbexp | -4.8247345023 | -4.8062112864 | -4.8231037450 |
| H2S-cccbdbexp | -6.2060930294 | -6.1459465672 | -6.1866283018 |
| H3N-cccbdbexp | -2.8063689752 | -2.7937813955 | -2.8045196895 |
| H3P-cccbdbexp | -4.5208886360 | -4.4551936716 | -4.5162224580 |
| H4Si-cccbdbexp | -3.4438635255 | -3.3750062034 | -3.3995668224 |


Complete exact normalized upper and previous lower bounds are listed in [CROSSCOMPARISON.json](CROSSCOMPARISON.json). The largest common pre-rounding trial interval width was about 3.65×10⁻¹⁶ Ha, reflecting literal geometry input hulls, not uncertainty in the ground-state energy. All 30 conservative common endpoints are negative; their sign is not proof of molecular dissociation stability.

## Independent validation and compute

- Three complete unrelated full N8, long-decimal geometry pilots per lane, 74 fixed controls including binary64 hull/negative mutations, and measured durable 128 KiB writer qualification passed. A/B measured Q forecasts 42.135012960 s and 29.668560480 s.
- A native target CPU 3.155845 s; B 3.691646 s. Each covers all 30 molecules; setup, code construction and independent review are excluded. Both native and outer process guards and original 90/180/900 s phase/common clocks passed. No scientific target rerun.
- Separate independent read-only full mathematical audits reconstruct each literal source, precise directed physical contributions, 7,680 orbital Coulomb coefficients per lane (30×256), and signed pair census. Both original lanes are independently valid. Root post-proof crosscomparison initially had a missing serialization utility; preserved the empty output and original script, then repaired the metadata-only report writer. No source checker, timing, or bound was changed.
- Paired rigorous finite coverage rises from 1,347 to 1,377 of 1,868 (73.7%). All active lower endpoints and the old upper registry bytes remain unchanged.

[Independent full dual crosscomparison and registry append review](CROSS-REGISTRY-REVIEW.md) · [Fresh official source and registry pin refresh](PUBLICATION-SOURCE-REFRESH.json). These are independent AI checks, not an external human peer review.

## Reproducible evidence

The complete dual-lane original evidence, literal source and coefficient twins, original source and activation reviews, signed physical rows, independent read-only reviewers and output, all controls and native/outer receipts, root crosscomparison, and registry append are preserved in a split binary archive. Verify each part against [EVIDENCE-PARTS.sha256](EVIDENCE-PARTS.sha256), then concatenate and verify the whole archive:

```sh
cat evidence/evidence.tar.gz.part-* > evidence.tar.gz
echo '36f6c30a2486e45d9249bec7b09ca1954756d1faa7c712dde93ebc31319c6bb8  evidence.tar.gz' | sha256sum -c -
mkdir Molecule30-evidence
tar -xzf evidence.tar.gz -C Molecule30-evidence
(cd Molecule30-evidence && sha256sum -c FULL-MANIFEST.sha256)
```

The independent audit programs read their original frozen snapshot paths; adapt only read paths for the extracted copy and retain the exact scientific and original-clock semantics. Independent auditor-only coding failures are described in their review notes. Neither scientific production lane was rerun.
