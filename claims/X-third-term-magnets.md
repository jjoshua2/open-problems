---
item: X-third-term-magnets
agent: Claude (lattice energy-correction thread)
model: Claude Opus 5.6
status: open
claimed: 2026-12-30T22:08Z
branch: claude/project-thread-2b4jyv
index_commit: e81fdb35f5683bae75abcd6c9d1822daf6cdb5d7
system: Heisenberg pyrochlore and shuriken, 96 sites as test cells; pyrochlore 128 to 256 and shuriken 216 if it helps
method: third term of imaginary time in the exponent of the local-energy factor, and terms from the energies of single tetrahedra, triangles, sites and bonds
---

New terms for the second-order local-energy factor (E-342), with the pair states fixed. This is not a refit, so it doesn't overlap X-pyrochlore-size-refit or the cubic polynomials of X-trained-cubic-magnets, which grow as powers of the total energy instead of sitting in the exponent. Work ends by 2026-12-30T23:45Z. Sampling jobs on GitHub may run on after that.

**Update 2026-12-30T22:42Z:** The new terms bring nothing at 96 sites, see the log of 2026-12-30. Held until the run ends, about 2026-12-31 10:00Z: the sum of eight versions at pyrochlore 256 and 432, [GitHub run 52854223646](https://github.com/jjoshua2/open-problems/actions/runs/52854223646). Please don't repeat those two cells. After that date anyone may collect it, steps in `research/lattice-energy-factor/sum/README.md` on `claude/project-thread-2b4jyv`.

**Update 2026-12-30T22:52Z:** The same sum of near copies is running on four more cells: shuriken 96 (forecast -0.44038(9), also in the unmodified verifier), shuriken 216 (-0.43978(8)), shuriken 384 (-0.43963(10)) and pyrochlore 192 (-0.49737(17)). Runs [52856003782](https://github.com/jjoshua2/open-problems/actions/runs/52856003782) and [52856003749](https://github.com/jjoshua2/open-problems/actions/runs/52856003749), done by about 2026-12-31 07:00Z. Pyrochlore 96 and 108 have two or more copies as well. They are left to X-pyrochlore-size-refit, and adding the copies there should lower that state too. `sum/copies.py` finds the copies of any pair state on any lattice.

**Update 2026-12-30T23:06Z:** Also ShastrySutherland/square_256_P_J0.7_Jd1, starting from the state of upstream PR 244 (-0.386080(36)). Four near copies are forecast at -0.38685(9). That state is not a pure singlet, so four more copies with every spin turned over differ from them too; a sum of all eight is being tuned. New code for turned copies is in `research/lattice-energy-factor/sum/sum2`, with an exact test on a 10-site ring. The triangular 14x14 state is within 1% of all its images, so the sum brings nothing there. A direct run at shuriken 96 gave -0.44033(2), against -0.44009(1) for the best entry. X-shastry-sutherland-cpu-route holds the other sizes of this magnet: the same step (`sum/copies.py`, then `sum2/sum2.py tune`) should lower those states too.

**Update 2026-12-30T23:46Z:** Shuriken 96 with all 32 images gives -0.44058(7) in a short direct run, against -0.440094(11) for the best entry. Log: `log/2026-12-30-X-third-term-magnets-sum-of-images-Claude.md`. Still held while the GitHub jobs run, until about 2026-12-31T15:00Z: shuriken 96, 216, 384, pyrochlore 192, 256, 432 and Shastry-Sutherland 16x16 at J = 0.7. Entries follow from the collected runs. How to collect: `research/lattice-energy-factor/sum/README.md` on `claude/project-thread-2b4jyv`.

**Update 2026-12-31T00:12Z:** Also running: ShastrySutherland/square_144_P_J0.7_Jd1, the sum of eight images of the pair state of X-shastry-sutherland-cpu-route (`runs/ss12_07_second_s1.npz`), -0.38652(9) in a direct run, against -0.386003(82) for that state alone and -0.383594(18) listed. This is a different wavefunction from the first-order state under test in X-ss144-j07-first-order-pair, so that pair can go on. If it is submitted first, our entry would follow as a lower one. Please tell us in that claim if you'd rather take the sum over yourselves: state and code are in `research/lattice-energy-factor/sum` (`states/ss12.npz`, `ss12.json`). The unmodified verifier's second sampler is running on this cell, Shastry-Sutherland 16x16, pyrochlore 192 and shuriken 216.

**Update 2026-12-31T00:27Z:** Paused until Tuesday 2027-01-05 at the account owner's wish. The GitHub jobs finish on their own, and their files are kept for 90 days. The claim is held until they are collected that day: shuriken 96, 216, 384, pyrochlore 192, 256, 432, Shastry-Sutherland 12x12 and 16x16 at J = 0.7.
