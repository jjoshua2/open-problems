# Four new exact finite Hubbard variational upper bounds: PA256 and tilted P288

These are first explicit finite rigorous upper inequalities for four previously missing literal QMBL instances. Both original native checker lanes passed and both independent actual read-only audits passed. Their complete signed canonical graphs, fixed physical dimer matching, charge allocation, exact local primitive CAR expectations and final rational energies agree.

| Instance | Physical upper (t/site) | Raw total upper (t) |
|---|---:|---:|
| Hubbard/square_256_PA_107_8_t12 | -701/2176 | -1402/17 |
| Hubbard/square_288_P_120_2 | -1/2 | -144 |
| Hubbard/square_288_P_120_4 | -13/30 | -624/5 |
| Hubbard/square_288_P_120_6 | -11/30 | -528/5 |

The construction covers the literal 16×16 x-periodic/y-antiperiodic cell with t2=-1/4 and the uniquely determined tilted 288-site periodic quotient (12,12),(-12,12). It uses a normalized, fixed local dimer charge-sector product and exact CAR hopping matrices. All interblock terms, including signed PA diagonal seams, were included and proved to have zero expectation by local charge orthogonality. Thus this is an application of a reusable certificate, not a Hamiltonian approximation or orbital optimization. The geometry of 50 sites and other active-owned cases were excluded.

Both complete unrelated PA400 and tilted392 generic fixtures passed 54 fixed controls and actual capacity timing. A and B native target CPU were 0.259899s and 0.534411s respectively, excluding proof code construction, review and publication; original full lane deadlines include generic runs and independent admission, and both target completions were before their original deadlines. No retries, resource exceptions, or new lower endpoints. These are not official leaderboard records or exact ground-state energies; the upper intervals are first-coverage finite variational inequalities.

Exact graph, endpoint and source hashes: [crosscomparison](CROSSCOMPARISON.json). All lower certificates unchanged.

The independent [crosscomparison and registry append audit](CROSSCOMPARISON-REVIEW.md) confirms the unchanged old table prefix and exactly four new matching rows. Paired finite coverage: 1,347 of 1,868 (72.1%).

Complete terminal evidence, including exact original signed graph proofs, literal raw source triples, independently reviewed source/activation, generic and target controls/audits, native and root resource/timing custody, original fixed clocks, and append evidence, is preserved in split gzip form. Verify every part with [part checksums](EVIDENCE-PARTS.sha256), then join and verify the archive and internal manifest:

```sh
cat evidence/evidence.tar.gz.part-* > evidence.tar.gz
echo 'e09ba83c3baa159d4ced00afd819b5b1e0440ef7e3b0da1501ab4233343a2b1d  evidence.tar.gz' | sha256sum -c -
mkdir Hubbard4-evidence
tar -xzf evidence.tar.gz -C Hubbard4-evidence
(cd Hubbard4-evidence && sha256sum -c FULL-MANIFEST.sha256)
```

Audit scripts use the original actual paths; adapt read paths for extracted evidence without changing scientific gates. Lane A's original inline read-only audit commands are recovered source text, with separate observed stdout transcription and no pre-run source file hash; not reexecuted. These reviews are independent AI checks, not human peer review.
