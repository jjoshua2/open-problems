# Nine residual scalar molecule first rigorous variational upper bounds — PASS

**All nine literal finite instances independently certified and registered.** Both independent directed implementations agree on every rounded outward total-Ha upper; all nine are negative. Current paired coverage becomes 1,389/1,868 (74.36%), with all lower bounds preserved. These are conservative variational trial uppers, not exact ground energies or official numerical leaderboard records.

This extends the fixed one-heavy s/p Gaussian method to AlH, MgH, NaH and the QUEST ClH/H2S source convention. All three open-shell MgH witnesses have exact highest-weight spin prefix with S_z=1/2; this certifies the trial's spin, not the ground state's spin. Both independent methods used exact source twins, pinned scalar ECP, exact displaced H and nuclear terms, complete signed Coulomb pair/exchange coefficients and outward arithmetic. Both generic complete N8 proofs and the N3 open-spin auxiliary, all83 controls, and both actual native target runs passed their original 90/180/900 clocks and caps. The largest union of the two independently computed trial-energy enclosures is about 1.264e-16 total Ha. That numerical precision does not measure the gap to the true ground state.

| Instance | Certified physical upper (Ha/e) | Raw total upper (Ha) |
|---|---:|---:|
| Molecule/AlH-R3.11389_q0_s0_none_bfd | -16836086637/40000000000 | -16836086637/10000000000 |
| Molecule/AlH-R3.11389_q0_s0_none_ccecp | -16108289399/40000000000 | -16108289399/10000000000 |
| Molecule/AlH-R3.11389_q0_s0_none_stu | -16281917423/40000000000 | -16281917423/10000000000 |
| Molecule/ClH-R2.40973_q0_s0_none_ccecp | -85634670093/80000000000 | -85634670093/10000000000 |
| Molecule/H2S-quest_q0_s0_none_ccecp | -7689531153/10000000000 | -7689531153/1250000000 |
| Molecule/HMg-R3.26866_q0_s1_none_bfd | -29403491/125000000 | -88210473/125000000 |
| Molecule/HMg-R3.26866_q0_s1_none_ccecp | -7881897631/30000000000 | -7881897631/10000000000 |
| Molecule/HMg-R3.26866_q0_s1_none_stu | -1395990311/6000000000 | -1395990311/2000000000 |
| Molecule/HNa-R3.56667_q0_s0_none_stu | -234694069/10000000000 | -234694069/5000000000 |

[Independent final cross-registry check](CROSS-REGISTRY-REVIEW.md) · [Exact crosscomparison](CROSSCOMPARISON.json) · [A actual review](Molecule9-LaneA-actual-target-independent-review-2027-01-02.md) · [B actual review](Molecule9-LaneB-actual-target-independent-review-2027-01-02.md).

## Complete reproducible proof evidence

35 verified binary chunks in `evidence/`; run `sha256sum -c ../PARTS.sha256` there, then concatenate in lexical order. Whole archive SHA256 `194a231f910ef2575ce1fe3ee2b5ed381fa54aed7cb5707e18382cc12d79186c`. Includes full both raw rows and proof certificates, actual source and peer checks, independent raw replay scripts, all control and native receipts, immutable authority and exact cross-registry audit. Prior B v1 source-only correction (QUEST label and four synthetic escapes) preserved; no scientific fixture or target was rerun.
