# Eleven first rigorous upper bounds for the literal scalar ccECP neutral atoms

**PASS: 11/11 actual fixed candidates independently matched**, exceeding the fixed 8/11 material gate. All eleven have a first explicit certified upper, using a fixed normalized orthonormal Cartesian s/p Gaussian determinant at a=1/16 with the named neutral isolated scalar semilocal ccECP Hamiltonian. No numerical wavefunction optimization, no alternate candidates, no sector/model substitution. The proof uses finite exact radial gamma integrals and antisymmetric Slater–Condon Coulomb terms, independently evaluated by midpoint polynomial and Laplace–Wick directed routes. These are finite variational upper bounds on the literal Hamiltonians; neither equality with the true ground energy nor a sampled leaderboard improvement is claimed.

| Instance | Certified upper (Ha/atom; also storage total) | Existing lower (Ha/atom) |
|---|---:|---:|
| Atom/Al_q0_s1_none_ccecp | -16031663057/10000000000 | -3340813/1500000 |
| Atom/B_q0_s1_none_ccecp | -19340920251/10000000000 | -3029087/1000000 |
| Atom/C_q0_s2_none_ccecp | -16495700913/5000000000 | -410355851060170676918626861/62041016167889688750000000 |
| Atom/Cl_q0_s1_none_ccecp | -90254981131/10000000000 | -15247521289707163612715571/867896182457910400000000 |
| Atom/F_q0_s1_none_ccecp | -93839917367/10000000000 | -28897306384714949354282934889/992656258686235020000000000 |
| Atom/N_q0_s3_none_ccecp | -50485905899/10000000000 | -219393219773744575585332424637/18594638074458373934720000000 |
| Atom/Ne_q0_s0_none_ccecp | -60321712487/5000000000 | -51511633573322776924661593714427/1231687381089153631896000000000 |
| Atom/O_q0_s2_none_ccecp | -35184589293/5000000000 | -22228356125061289290411626039/1162164879653648370920000000 |
| Atom/P_q0_s3_none_ccecp | -11715672947/2500000000 | -626253375840783582494405779787/82333712868374490768000000000 |
| Atom/S_q0_s2_none_ccecp | -66805203711/10000000000 | -15759034048612598949221915177/1323541678248313360000000000 |
| Atom/Si_q0_s2_none_ccecp | -29673944023/10000000000 | -3065924279223339885993675209/686114273903120756400000000 |

Both actual generic runs: 40/40 controls each, two unrelated full-shape complete Gaussian/ccECP proofs. All target total/physical intervals overlap, width <=1e-8 Ha and independently exactly identical 1e-10 Ha upward rounded endpoints. A independent actual target 2,816 Coulomb coefficients, 138 signed pairs and 630 alternate directed interval containment checks; B independently verified 253 literal signed radial terms and 138 pairs, with normalized Coulomb table on every row. A target CPU 0.368470 s; B target CPU 0.539696 s for all eleven, excluding method development, setup and independent review. No wavefunction optimization time. Original fixed source proof reservation 1da24292c1a2c2e4ce1537c6d1a239c338ff9d3b. Source conventions at official main/pin 05ae8fd7ab5a4e4baf336d4f658590397ecec1fc, active lower e62e795968c0c28c730a4c78d1324512d4bb8c86 unchanged.

Independent actual A target review SHA256 ea76ee7edd3f32507aad9a6d291de046c5a06f89c142e00607f0df8e450dca74; B target review ca6541ec782df0e1df6d36d30da5cbf3dfda0e2167058ce50a1363d0abc89695; crosscomparison SHA256 f53746b66d674c38ee0250991c0ff99bf0beaf657becbaf7bec172ef1bc2babd, comparison review 4c670bb16ba0cf75d57cce5519abf3e71518a29e5199c5cb46e456a07c5ea175 (comparison freeze preceded B independent scientific PASS; B actual review subsequently completed). A and B target external native receipts 93df070ff99aeb28b54e794dd5b0ed1d060e48012e3740da391c877567bcad55 and b61508e7976a8f13407594be86bcc24a4ff141bdb60ee98a1d65d2b3c647ef6e, both native0, resource/timing/literal source controls pass. Original metadata-only root setup failure before any scientific clock was preserved; exact narrow raw-roster parse repair independently verified and all actual proof runs followed one original 600 s combined clock.

Coverage 1,113 → **1,124 / 1,868 (60.2%)** with both rigorous upper and lower bounds. Lower coverage remains 1,868/1,868. The current explicit upper ledger contains all 11 additions and no changed prior entry.

## Reproduction evidence

Download all 29 sequential parts, plus the two checksum lists.

```sh
sha256sum -c parts.sha256
cat part-* > Atom11-final.tar.gz
sha256sum Atom11-final.tar.gz
mkdir evidence
tar -xzf Atom11-final.tar.gz -C evidence
(cd evidence && sha256sum -c ../files.sha256)
```

Concatenated archive 1,844,081 bytes, SHA256 `e72f2b29b51c55a134d7955c127423b935e1a060839fffc6c33ba72fbf421270`. Complete scientific inputs, code, target proofs, generic controls, original and repaired metadata controllers, raw actual receipts and independent audits are preserved. Only private review locator labels were redacted in text (see REVIEW-LABEL-REDACTIONS.json with original vs archived hashes); source and scientific proof bytes unchanged. These exact hashes and canonical comparison attest to the finite bound, not human peer review or official leaderboard acceptance.
