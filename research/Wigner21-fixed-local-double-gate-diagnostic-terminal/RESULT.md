# Fixed Wigner21 radial candidate: exact local obstruction found

**Terminal diagnostic: STRICT_NEGATIVE (local certificate NONWIN).** No new energy lower bound, full certificate, phase conclusion, optimization, or leaderboard submission.

The frozen bounded-active-set proposal (candidate SHA-256 `a14e62b627042bbff99bfd84605352b953d94fee3f4ac554ea17ebf6d5062cd4`) does not satisfy the particular sufficient radial inequality. The new two-stage stop/resume transport actually ran and both live map observations passed under the original clock; the previous transport failure was not a mathematical result.

A directed MPFR-256 calculation found mask 4 at cell 87's exact midpoint (r=1367818554868935249/288230376151711744), approximately 4.7455739160156245. The branch is (D-\mathrm{loss}-(\varepsilon^2/4)h_B). Its rigorous upper endpoint is the exact dyadic

```
-98804102362928660603582763678154986054499806119786756129856702245325066517504 * 2^(-294)
```

approximately **−3.104246868828549 × 10⁻¹²**. The minimum of eight branches is therefore strictly negative there. This is a genuine violation of the certificate's sufficient inequality, not a contradiction of the physical energy result or of crystallization. The 700 preceding branch cells all passed; execution stopped on the first exact negative point, so no claim is made about the remaining cells. Of these 700 certified local checks, 6 used direct enclosures, 154 monotonicity, and 540 signed Taylor bounds.

### Independent verification and custody

- Fresh build and generic phases passed; 24 scientific and 24 transport controls, 580 measured full-shape calls, 20.491461952 s qualification.
- Both target stopped and resumed maps authenticated exactly eight allowed identities, the same native child before and after SIGCONT, and the release token before numerical input.
- Actual target native and direct parent exit zero. The target took 9.112712026 s under the locked 60 s clock; the external peak RSS was 36,978,688 bytes.
- An independent reviewer rehashed the source, manifests and native receipts, replayed the actual raw maps and exact rational proof-row audit on the 700 recorded cells. This was not a fresh independent numerical evaluation of the radial functions; the independent review is supplied in full.

See [independent terminal review](TARGET-INDEPENDENT-REVIEW.md) and [archive reconstruction](ARCHIVE.md). The earlier metadata-only failed setup is preserved separately in the archive. The original claim is closed; no retiming or same-candidate retry is authorized.

### Research implication

The candidate was extremely close at this specific tested point but is not a valid certificate. A future, separately reserved optimization could use this exact offending branch, a provable positive slack margin and independent full-domain validation rather than merely increasing numerical precision or repeating the same frozen candidate. No claim that this will fix all other cells or improve a finite energy bound. The previously published certified energy registry is unchanged (1,086 explicit uppers, 1,868 lowers).
