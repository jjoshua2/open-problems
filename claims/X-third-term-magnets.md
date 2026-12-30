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
