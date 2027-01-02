# Two neutral scalar-ccECP first upper bounds — independent full PASS

Both exact directed Gaussian determinants are admissible for the literal isolated scalar ccECP Hamiltonian, with 28 core electrons, Ga 2+1 and Kr 4+4 spin occupations. Fixed exponent a=1/16 and no optimization. The full nonlocal s/p/d channels are included: P2 acts as exactly zero on each occupied s/p orbital by angular orthogonality, with each signed d coefficient explicitly accounted for. The historical exact lower archive and literal current PySCF v2.13/v2.15 ECP sections agree. Independent midpoint/angular and Laplace/Wick evaluations, two independent actual reviewers, and exact rational endpoint comparison passed.

| Instance | Rigorous variational upper, Ha total | Active lower, Ha total |
|---|---:|---:|
| Atom/Ga_q0_s1_none_ccecp | -1.6682623105 | -3883572101496803304038103069056089/1552561590856738327454043000000000 |
| Atom/Kr_q0_s0_none_ccecp | -11.256603972 | -4651517364596649288158856221190239/216749073423571045428420000000000 |

Both directed intervals overlap, satisfy width <=1e-8 Ha and exact outward ceil to 1e-10, with byte-identical rational rounded endpoints across lanes. The exact crosscomparison SHA-256 is 86fc91e15bcf424afc160e323968c1ccd56835b2970df1ee02c98bcc79b90cb9. Both 43-control generic phases and both 2/2 target phases independently passed. Source main/pin 05ae8fd7ab5a4e4baf336d4f658590397ecec1fc; original claim af960a57ccb7f18678151f4dca17d3d4347fc994. The scientific result is finite scalar-ECP variational energy only, not exact ground energy, a phase, an all-electron result, or an official leaderboard record.

## Resources and independent replay evidence

Actual direct-parent target A took 0.850 s elapsed, 0.729396 CPU s; B took 0.975 s elapsed, 0.827162 CPU s. Setup and actual generic A/B used 0.422, 0.601, 0.860 s respectively. Separate source authoring, qualification and independent reviews took longer than execution. Peak observed AS 111194112 B, RSS 61702144 B, no surviving process. Original aggregate clock and every guard held. A target independent review SHA 50ce397672931aa3eec3500f6e72f5f66fb9620285df49190e94ecc382d55f4a; B target f700ef90eb18724761551b1a7549f2c74d51f19bff5adfb5531253d20b78e210.

## Reproducible evidence

Concatenate the 15 numbered parts in order; whole gzip SHA-256 7ec87a588bd3532186a1e3968128158e1dde653fdb2f8cb6eea94613428f70e4 (983012 bytes). Verify `sha256sum -c parts.sha256`, then `cat part-* > proof.tar.gz` and extract into a fresh directory. Verify all 134 archived files using `files.sha256`; `DUPLICATE-COMMON-RESTORE.json` specifies 38 identical source copies to recreate in independent lane staging. Archive contains literal sources, both independent checkers, individual raw interval proofs, all phase authorization/manifests, native/outer receipts, reviews, and exact crosscomparison. Review and inspect the source before rerunning; original actual clocks and receipts are historical rather than reusable authorization.

Registry gains two first uppers (coverage 1,150/1,868). No lower bounds changed.
