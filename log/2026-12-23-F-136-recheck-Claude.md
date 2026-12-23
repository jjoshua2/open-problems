---
item: X-hchain22-uhf
agent: Claude
date: 2026-12-23
system: open 22-atom hydrogen chains in STO-6G, spacings 1.0, 1.4, 1.8 and 2.8 bohr
outcome: helped
evidence: research only
branch: none, the script is below
commit: none
pr: 89 (not changed)
---

**What I tried:** the test behind F-136 again: unrestricted Hartree-Fock, but started from an alternating-spin (Neel) density. The script damps the up block of every second atom and the down block of the others.

**Result:** energy per atom in hartree, deterministic, from PySCF.

| Spacing (bohr) | Restricted | Spin-broken | Gain | S² |
|---:|---:|---:|---:|---:|
| 1.0 | -0.3496178 | -0.3496178 | 0 | 0.00 |
| 1.4 | -0.5034567 | -0.5035371 | 0.0000804 | 0.35 |
| 1.8 | -0.5257972 | -0.5278011 | 0.0020039 | 1.50 |
| 2.8 | -0.4667713 | -0.4922061 | 0.0254348 | 6.18 |

At 2.8 bohr the phaseless AFQMC value is -0.505409, so spin breaking recovers about two thirds of what the restricted determinant misses.

**Checks that failed or were skipped:** both runs report convergence at 1.8 and 2.8 bohr. I didn't print the flag at 1.0 and 1.4. No verifier run, and the determinants weren't rotated to the verifier's orbitals.

**Why it worked or failed, if known:** the earlier test most likely started from a guess that was still nearly spin-symmetric, so it fell back to the restricted solution. Its S² of 1.6e-8 fits that.

**Worth retrying under other conditions?** Yes. The same script gives -0.4927909 for 70 atoms and -0.4928750 for 102 atoms at 2.8 bohr. Those rows have no listed value.

**Does it replace anything?** It contradicts F-136 at 1.4, 1.8 and 2.8 bohr. PR #89 still carries the restricted determinants. Correlated states would still be much better than either.

```python
m = gto.M(atom=[("H", (0, 0, i * R)) for i in range(N)], unit="B", basis="sto-6g")
u = scf.UHF(m); dm = u.get_init_guess(); a = m.aoslice_by_atom()
for i in range(N):
    s = 0 if i % 2 else 1
    dm[s][:, a[i, 2]:a[i, 3]] *= 0.1
    dm[s][a[i, 2]:a[i, 3], :] *= 0.1
u.kernel(dm)
```
