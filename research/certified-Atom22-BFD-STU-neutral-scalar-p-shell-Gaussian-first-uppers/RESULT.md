# Twenty-two neutral scalar BFD/STU continuum atoms: first certified variational upper bounds

All 22 fixed full-continuum normalized s/p Gaussian determinant energy inequalities passed two independent directed implementations and independent read-only full proof audits, with literal official source twins and coefficient sections pinned. Both methods agree exactly on every upward-rounded upper endpoint to 1e−10 Ha. The common materiality gate was at least 16 negative uppers, and all 22 passed. These are valid finite-system variational upper inequalities, not exact ground energies, model accuracy, or official sampled/leaderboard records. No optimization was done.

The scalar Burkatzki–Filippi–Dolg (BFD) and Stuttgart (STU) ECP variants are used literally, with CPP omitted in STU as specified. The common centered Cartesian Gaussian exponent is a=1/16, occupied s/p orbitals selected for the exact electron counts and spin. The radial one-body terms include signed ECP coefficients and explicit zero D-projector overlaps; electron repulsion includes exactly the normalized direct and same-spin exchange terms. All 256 orbital integral coefficients per row agree between the independent methods. The 22 actual sources and exact lower rows are listed in the proof archive.

## Rigorous upper bounds (total Ha, atom factor 1)

Values are the exact conservative upward-rounded endpoints, with no stronger lower-bound claim.

| Instance | Certified upper (Ha) | Existing rigorous lower (Ha, rounded here only) |
|---|---:|---:|
| Atom/Al_q0_s1_none_bfd | -1.6756884008 | -2.365245 |
| Atom/Al_q0_s1_none_stu | -1.6204379746 | -2.371018 |
| Atom/B_q0_s1_none_bfd | -1.9435196557 | -3.184997 |
| Atom/B_q0_s1_none_stu | -1.9299076930 | -3.193333 |
| Atom/C_q0_s2_none_bfd | -3.3355897615 | -6.672600 |
| Atom/C_q0_s2_none_stu | -3.3273311120 | -6.673866 |
| Atom/Cl_q0_s1_none_bfd | -9.0734690471 | -17.683379 |
| Atom/Cl_q0_s1_none_stu | -9.0692452986 | -17.808749 |
| Atom/F_q0_s1_none_bfd | -9.3899169650 | -29.179255 |
| Atom/F_q0_s1_none_stu | -9.3761722025 | -29.670079 |
| Atom/N_q0_s3_none_bfd | -5.0611620716 | -11.875963 |
| Atom/N_q0_s3_none_stu | -5.0593256701 | -11.963903 |
| Atom/Ne_q0_s0_none_bfd | -12.0641971972 | -41.974998 |
| Atom/Ne_q0_s0_none_stu | -12.0590780531 | -42.748205 |
| Atom/O_q0_s2_none_bfd | -7.0554358946 | -19.230123 |
| Atom/O_q0_s2_none_stu | -7.0538201831 | -19.450474 |
| Atom/P_q0_s3_none_bfd | -4.7515264520 | -7.648391 |
| Atom/P_q0_s3_none_stu | -4.7475197389 | -7.683492 |
| Atom/S_q0_s2_none_bfd | -6.7404981007 | -11.979928 |
| Atom/S_q0_s2_none_stu | -6.7207719299 | -12.044846 |
| Atom/Si_q0_s2_none_bfd | -3.0353394979 | -4.483391 |
| Atom/Si_q0_s2_none_stu | -2.9916730541 | -4.495689 |


The largest bound interval for the evaluation of the **fixed trial energy**, before final conservative tick rounding, was approximately 8.85×10⁻⁵⁵ Ha across the independent proofs. That is numerical arithmetic precision on this deliberately inexpensive trial, not an energy gap to the true ground state.

## Validation

- Both original generic fixture lanes passed all 46 named positive and negative controls, two complete unrelated eight-electron proof fixtures, and actual 96 KiB writer qualification.
- Original generic qualifications: A 12.047770824 s; B 14.194525500 s. Both actual target runs passed separate original 120 s phase deadlines and the original 600 s aggregate admission clocks; no retries.
- Native target CPU: A 0.905625 s; B 0.838969 s, excluding source implementation, reviews and publication. Independent full read-only rechecks verified each literal source, all 5,632 exact ERI coefficients per lane, 116 occupied one-body records, 276 pair terms and every radial/projector term and outward endpoint. The extra verifier arithmetic was not used to select or optimize trial parameters.
- [Exact dual crosscomparison](CROSSCOMPARISON.json) · [independent crosscomparison audit](CROSSCOMPARISON-REVIEW.md).
- The canonical finite-upper registry gains exactly 22 missing entries, from 1,321 to 1,343 of 1,868 paired upper/lower bounds (71.9%); all lower rows unchanged. The full source pins, actual proof records, checksum manifests, controls, author checker sources, review arithmetic, native/process receipts and original independent reviews are in the reproducible archive.

## Reproducible evidence

The exact archive is split into numbered binary parts. Verify each part against [EVIDENCE-PARTS.sha256](EVIDENCE-PARTS.sha256), then concatenate and verify the entire gzip archive before extraction:

```sh
cat evidence/evidence.tar.gz.part-* > evidence.tar.gz
echo 'fa1442851fe300f85e56d469ca02b323f4b5b6b51a117216ebd389329be2ddc0  evidence.tar.gz' | sha256sum -c -
mkdir Atom22-evidence
tar -xzf evidence.tar.gz -C Atom22-evidence
(cd Atom22-evidence && sha256sum -c FULL-MANIFEST.sha256)
```

The independent audit source paths and role checks are scoped to their original frozen snapshot; adapt read paths when auditing an extracted copy, and distinguish the reconstructed A inline audit sources from separately stored executed files (see AUDIT-SOURCE-CUSTODY.md in the archive). The original checkers were executed once each under the stated clocks; do not treat a subsequent replay as an original result.

[Registry append independent review](REGISTRY-INDEPENDENT-REVIEW.md) · [Fresh official-source and registry pin refresh](PUBLICATION-SOURCE-REFRESH.json). Independent evaluations are AI-checked, not a human peer review.
